"""Small Euclid DR1 and SPHEREx DR1/QR3 image cutouts from IRSA.

SPHEREx panels are individual LVF exposures, not broadband mosaics: each
pixel has a different wavelength within the detector's wavelength interval.
"""
from concurrent.futures import ThreadPoolExecutor
import io
import math
from pathlib import Path
import re
from urllib.parse import urlencode, urlsplit
import numpy as np
from astropy.io import fits
from astropy.io.votable import parse
from downloads import fetch_bytes, download_file
from range_cutout import remote_fits_cutout


def sia_rows(collections, ra, dec, size):
    params = [('COLLECTION', name) for name in collections]
    params += [('POS', f'CIRCLE {ra} {dec} {size/60/math.sqrt(2)}'), ('MAXREC', '10000')]
    data = fetch_bytes('https://irsa.ipac.caltech.edu/SIA?'+urlencode(params), timeout=90)
    result = parse(io.BytesIO(data))
    for resource in result.resources:
        for info in resource.infos:
            if info.name == 'QUERY_STATUS' and info.value in ('ERROR','OVERFLOW'):
                raise RuntimeError(f'SIA {info.value}: {info.content or "incomplete metadata"}')
    return result.get_first_table().to_table(use_names_over_ids=True)


def euclid_collections():
    # Verified against euclid.observation_euclid_dr1.collection on 2026-11-14.
    # Avoid a costly full-sky DISTINCT TAP query on every finder chart.
    return ['euclid_dr1_deep_DpdMerBksMosaic', 'euclid_dr1_wide_DpdMerBksMosaic']


def _save_cutout(job):
    url, filename, label, ra, dec, size = job
    filename = Path(filename)
    temporary = filename.with_suffix('.download.fits')
    if '/ibe/data/' not in urlsplit(url).path:
        raise ValueError('Refusing full-image access: an IBE cutout URL is required')
    parts = urlsplit(url)
    if parts.hostname == 'irsacloud.ipac.caltech.edu':
        url = parts._replace(netloc='irsa.ipac.caltech.edu').geturl()
    cutout_url = url+'?'+urlencode({'center':f'{ra},{dec}deg', 'size':f'{size}arcmin', 'gzip':'false'})
    try:
        download_file(cutout_url, temporary, timeout=90)
        with fits.open(temporary) as hdul:
            image = next((hdu for hdu in hdul if hdu.data is not None
                          and isinstance(hdu.data, np.ndarray) and hdu.data.ndim == 2
                          and hdu.header.get('CTYPE1','').startswith('RA')), None)
            if image is None or not np.isfinite(image.data).any():
                return None
            product = fits.PrimaryHDU(np.array(image.data, copy=True), image.header.copy())
            product.header['SURVEY'] = label
            product.header['ORIGURL'] = url
        product.writeto(filename, overwrite=True)
        return {'file':str(filename),'label':label}
    except Exception as error:
        if label.startswith('Euclid'):
            try:
                print(f'{label}: server cutout unavailable; using bounded HTTP ranges', flush=True)
                product = remote_fits_cutout(job[0], ra, dec, size)
                product.header['SURVEY'] = label
                product.header['ORIGURL'] = job[0]
                product.writeto(filename, overwrite=True)
                return {'file':str(filename),'label':label}
            except Exception as fallback_error:
                error = fallback_error
        print(f'{label} unavailable: {error}', flush=True)
        return None
    finally:
        if temporary.exists():
            temporary.unlink()


def _fetch(jobs, workers):
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return [item for item in pool.map(_save_cutout, jobs) if item]


def query_euclid_fits(ra, dec, size=1.667, workers=4):
    table = sia_rows(euclid_collections(), ra, dec, size)
    chosen = {}
    # Prefer the mosaic whose centre is nearest the requested field. These are
    # overlapping small mosaics; download the cutout, never a GB-scale parent.
    def distance(row):
        return ((float(row['s_ra'])-ra)*math.cos(math.radians(dec)))**2+(float(row['s_dec'])-dec)**2
    for row in sorted(table, key=distance):
        url = str(row['access_url'])
        if '/euclid/dr1/' not in url or 'BGSUB' not in url:
            continue
        for band, marker in [('VIS','MOSAIC-VIS'),('Y','MOSAIC-NIR-Y'),('J','MOSAIC-NIR-J'),('H','MOSAIC-NIR-H')]:
            if marker in url and band not in chosen:
                chosen[band] = (url, f'{band}_EUCLID_DR1.fits', f'Euclid DR1 {band}', ra, dec, size)
    return _fetch(chosen.values(), workers)


def query_spherex_fits(ra, dec, size=1.667, workers=4, detectors=range(1,7)):
    table = sia_rows(['spherex_dr1','spherex_qr3'], ra, dec, size)
    chosen = {}
    for row in sorted(table, key=lambda row:float(row['t_min']), reverse=True):
        url = str(row['access_url'])
        match = re.search(r'D([1-6])_spx_', url)
        if match is None:
            continue
        detector = int(match.group(1))
        if detector in chosen:
            continue
        release = 'QR3' if '/qr3/' in url else 'DR1'
        label = f'SPHEREx {release} D{detector}'
        chosen[detector] = (url, f'D{detector}_SPHEREX.fits', label, ra, dec, size)
    return _fetch([chosen[k] for k in sorted(chosen) if k in detectors], workers)
