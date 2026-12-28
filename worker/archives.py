"""Position-only public archive searches. Return metadata before loading images."""
from datetime import datetime, timezone
from functools import partial
import json
import math
import re
from urllib.parse import parse_qs, urlsplit

import requests
from astropy.time import Time

from archive_tables import csv_rows, query, sia_params, tap, votable
from core import fetch
from observations import Visit, radius
import widefield


def number(text):
    try:
        value = float(text)
        return value if math.isfinite(value) else None
    except (ValueError, TypeError):
        return None


def red(band):
    if band.upper() in ('F861', 'F660'):
        return True
    return bool(re.match(r'^(?:[riyzjhk]|[oO]pen$|ch4|brg|nb|h2|w-[asc]-(?:i|z|y|r)|F(?:0?[6789]\d\d|[12]\d\d|3[0-6]\d)[wnm])', band, re.I))


def circle(field):
    return f'{field.ra} {field.dec} {field.width * .82 / 3600:.9f}'


def skymapper(field):
    params = dict(**sia_params(field), BAND='i,z', INTERSECT='COVERS', RESPONSEFORMAT='CSV')
    raw = fetch('https://api.skymapper.nci.org.au/public/siap/dr4/query', params, timeout=16, attempts=1)
    for r in csv_rows(raw, 'get_fits'):
        start = float(r['mjd_obs'])
        if r['band'] not in ('i', 'z') or not r['get_fits']:
            continue
        yield Visit('skymapper', 'SkyMapper DR4', r['band'], start, start + float(r['exptime'])/86400,
                    r['unique_image_id'], 'SkyMapper DR4', (r['get_fits'],),
                    preference=number(r.get('mean_fwhm')) or 10)


CADC = 'https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca'
CAMERAS = {
    'cpapir': ('cpapir', 'CPAPIR'), 'wircam': ('wircam', 'CFHT WIRCam'),
    'megaprime': ('megacam', 'CFHT MegaCam'), 'megacam': ('megacam', 'CFHT MegaCam'),
    'cfhtir': ('cfhtir', 'CFHT-IR'), 'cfh12k': ('cfh12k', 'CFH12K'),
    'suprimecam': ('suprime', 'Subaru Suprime-Cam'), 'niri': ('niri', 'Gemini NIRI'),
    'flamingos2': ('f2', 'Gemini FLAMINGOS-2'), 'f2': ('f2', 'Gemini FLAMINGOS-2'),
    'gsaoi': ('gsaoi', 'Gemini GSAOI'), 'gmosn': ('gmos-n', 'Gemini GMOS-N'),
    'gmoss': ('gmos-s', 'Gemini GMOS-S'),
}


def cadc(field, omm=False):
    collections = "'OMM'" if omm else "'CFHT','CFHTWIRWOLF','CFHTMEGAPIPE','SUBARUCADC','GEMINI'"
    query_date = datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%S')
    sql = f"""SELECT TOP 2500 o.collection,o.instrument_name,o.telescope_name,
    p.productID,p.time_bounds_lower,p.time_bounds_upper,p.energy_bandpassName,
    p.calibrationLevel,a.uri,a.contentLength FROM caom2.Observation AS o
    JOIN caom2.Plane AS p ON o.obsID=p.obsID JOIN caom2.Artifact AS a ON p.planeID=a.planeID
    WHERE o.collection IN ({collections}) AND o.intent='science'
    AND p.calibrationLevel>={1 if omm else 2} AND p.dataProductType='image'
    AND p.dataRelease<'{query_date}' AND a.productType='science'
    AND 1=INTERSECTS(CIRCLE('ICRS',{field.ra},{field.dec},{radius(field):.7f}),p.position_bounds)
    ORDER BY p.time_bounds_lower"""
    for r in tap(CADC + '/argus/sync', sql, 'productid'):
        instrument = re.sub('[^a-z0-9]', '', r['instrument_name'].lower())
        camera = CAMERAS.get(instrument)
        band = r['energy_bandpassname'].strip()
        uri = r['uri']
        if not camera or not red(band) or not re.search(r'\.fits(?:\.fz|\.gz)?$', uri, re.I):
            continue
        key, title = camera
        start, end = number(r['time_bounds_lower']), number(r['time_bounds_upper'])
        level = int(r['calibrationlevel'])
        product = r['productid']
        kind = 'exposure'
        if key == 'suprime' and re.fullmatch(r'SUPA\d+p', product) and start and end and end-start <= 1:
            kind = 'exposure'
        elif level > 2 or start is None or end is None or end-start >= 1:
            kind = 'coadd'
        elif key == 'cpapir':
            if '_SCIRED' in product:
                kind = 'visit stack'
            elif not re.fullmatch(r'C\d+_\d+_SCI', product, re.I):
                kind = 'nightly stack'
        elif key == 'wircam' and product.endswith('s'):
            kind = 'exposure'
        urls = [query(CADC + '/caom2ops/sync', ID=uri, CIRCLE=circle(field))]
        if re.fullmatch(r'cadc:[\w-]+/[\w.+-]+', uri) and (omm or 0 < (number(r['contentlength']) or 0) < 72_000_000):
            direct = CADC + '/data/pub/' + uri.split(':', 1)[1]
            if omm:
                urls = [direct, *urls] if level >= 2 else [direct]
            else:
                urls.append(direct)
        credit = f"CADC · {r['collection']} · {r['telescope_name']} · {r['instrument_name']}"
        # A sequence stack and an input cannot be independent epochs. Dithers
        # on the same night also cannot form a candidate pair.
        rank = 0 if kind == 'visit stack' else 1 if level >= 2 else 2
        yield Visit(key, title, band, start, end, product, credit, tuple(urls), kind=kind, preference=rank)


NOIR = {
    'decaps_dr2': ('decaps2', 'DECaPS DR2'), 'smash_dr2': ('smash', 'SMASH DR2'),
    'delve_dr3': ('delve', 'DELVE DR3'), 'des_dr2_se': ('des', 'DES DR2'),
    'calibrated_all': ('decam', 'DECam'), 'splus_dr1': ('splus', 'S-PLUS DR1'),
}


def noirlab(field, collection):
    raw = fetch('https://datalab.noirlab.edu/sia/' + collection, sia_params(field),
                timeout=24, limit=30_000_000, attempts=1)
    for r in votable(raw):
        if r.get('prodtype', '').lower() != 'image' or not red(r.get('obs_bandpass', '')):
            continue
        url = r['access_url']
        filename = parse_qs(urlsplit(url).query).get('siaRef', [''])[0]
        if not filename or not url.startswith('https://datalab.noirlab.edu/svc/cutout?'):
            continue
        key, title = NOIR[collection]
        if collection == 'calibrated_all':
            if r.get('instrument_name') != 'DECam':
                continue
            if r.get('project_code') == '2012B-0001':
                key, title = NOIR['des_dr2_se']
        # Data Lab's SIA may label every entry Stack, even _immasked and
        # _ooi_ single exposures. Validate them against their native headers.
        if filename.lower().endswith('_immasked.fits.fz'):
            if key == 'decam' and 'des' in r.get('obs_collection', '').lower():
                key, title = NOIR['des_dr2_se']
            kind = 'check FITS'
        elif '_ooi_' in filename or '_opi_' in filename or r.get('proctype', '').lower() == 'instcal':
            kind = 'exposure'
        else:
            kind = 'coadd'
        start = None
        # Some SIA rows contain a spurious leading 5 in mjd_obs.
        if kind == 'exposure':
            try:
                start = float(Time(r['date_obs'].strip('Z')).mjd)
            except (KeyError, ValueError):
                start = number(r.get('t_min'))
        end = start + (number(r.get('exptime')) or 0) / 86400 if start else None
        credit = 'NOIRLab · ' + (r.get('obs_collection') or title)
        band = r['obs_bandpass'].split()[0]
        if key == 'splus' and len(band) == 1:
            band = band.lower()
        exposure = re.match(r'D(\d+)_', filename)
        uid = 'DECam-' + str(int(exposure[1])) if exposure else filename
        rank = {'Y': 0, 'z': .1, 'i': .2, 'r': .3}.get(band, 1)
        if kind == 'exposure' and start is None:
            kind = 'check FITS'
        yield Visit(key, title, band, start, end, uid, credit, (url,), kind=kind,
                    preference=(number(r.get('seeing')) or 5) + rank)


def irsa(field, euclid=False, scans=None):
    names = (['euclid_DpdNirCalibratedFrame', 'euclid_DpdVisCalibratedQuadFrame',
              'euclid_dr1_DpdNirStackedFrame', 'euclid_dr1_DpdVisStackedFrame'] if euclid else
             scans or ['twomass_allsky', 'twomass_sixxfull', 'twomass_calibration'])
    params = [('POS', f'CIRCLE {field.ra} {field.dec} {radius(field):.8f}'), ('MAXREC', '1200')]
    params.extend(('COLLECTION', s) for s in names)
    raw = fetch('https://irsa.ipac.caltech.edu/SIA', params, timeout=27, limit=32_000_000, attempts=1)
    seen = set()
    for r in votable(raw):
        url = r['access_url']
        if '/ibe/data/' not in url or not re.search(r'\.fits(?:\.gz|\.fz)?$', url):
            continue
        name = r['obs_collection']
        start, end = number(r['t_min']), number(r['t_max'])
        band = r.get('energy_bandpassname', '')
        if not band or start is None or end is None:
            continue
        if euclid:
            if not re.search(r'(?:NIR|VIS)', url, re.I) or re.search(r'MASK|WEIGHT|RMS|FLAG|BKG', url):
                continue
            key, title = 'euclid', 'Euclid'
            kind = 'visit stack' if 'StackedFrame' in name else 'exposure'
        else:
            if '/image/' not in url or not re.search(r'/[jhk]i\d+\.fits', url, re.I):
                continue
            band = {'K': 'Ks'}.get(band, band)
            key, title = ('2mass6x', '2MASS 6×') if 'sixx' in name else ('2mass', '2MASS')
            kind = 'scan'
        uid = url.split('/')[-1] if euclid else '/'.join(url.split('/')[-4:])
        if (uid, band) in seen:
            continue
        seen.add((uid, band))
        cut = query(url, center=f'{field.ra},{field.dec}deg', size=f'{max(35, field.width*1.6)}arcsec', gzip='false')
        yield Visit(key, title, band, start, end, uid, 'IRSA · ' + name, (cut,), kind=kind)


def ptf(field):
    url = 'https://irsa.ipac.caltech.edu/ibe/search/ptf/images/level1'
    params = dict(POS=f'{field.ra},{field.dec}', ct='csv', where='fid=2',
                  COLUMNS='pfilename,obsmjd,exptime')
    for r in csv_rows(fetch(url, params, timeout=23, attempts=1), 'pfilename'):
        name = r['pfilename'].lstrip('/')
        if '..' in name or not name.endswith('.fits'):
            continue
        start = float(r['obsmjd'])
        cut = query(url.replace('/search/', '/data/') + '/' + name, center=f'{field.ra},{field.dec}',
                    size=f'{max(60, field.width*1.6)}arcsec', gzip='false')
        yield Visit('ptf', 'PTF / iPTF', 'R', start, start+float(r['exptime'])/86400,
                    name.split('/')[-1], 'IRSA · PTF', (cut,))



ESO_PROGRAMS = {
    'ULTRAVISTA': ('ultravista', 'UltraVISTA'), 'GALACTICNUCLEUS': ('galacticnucleus', 'GALACTICNUCLEUS'),
    'VVVX': ('vvv', 'VISTA VVV / VVVX'), 'VVV': ('vvv', 'VISTA VVV / VVVX'),
    'VIKING': ('viking', 'VISTA VIKING'), 'VHS': ('vhs', 'VISTA VHS'), 'VMC': ('vmc', 'VISTA VMC'),
    'VIDEO': ('video', 'VISTA VIDEO'), 'VISIONS': ('visions', 'VISIONS'), 'VEILS': ('veils', 'VEILS'),
    'SHARKS': ('sharks', 'SHARKS'), 'GCAV': ('gcav', 'GCAV'), 'VINROUGE': ('vinrouge', 'VINROUGE'),
    'KIDS': ('kids', 'KiDS DR5'), 'VPHAS': ('vphas', 'VPHAS+'), 'ATLAS': ('vst-atlas', 'VST ATLAS'),
}


def eso(field):
    date = datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%S')
    sql = f"""SELECT TOP 2000 dp_id,obs_publisher_did,obs_collection,instrument_name,obs_title,
    dataproduct_subtype,calib_level,filter,t_min,t_max FROM ivoa.ObsCore
    WHERE dataproduct_type='image' AND calib_level >= 2 AND obs_release_date <= '{date}'
    AND instrument_name IN ('VIRCAM','OMEGACAM','OmegaCAM','HAWKI','FORS2','WFI','ISAAC','SOFI')
    AND 1=INTERSECTS(CIRCLE('ICRS',{field.ra},{field.dec},{radius(field):.8f}),s_region)
    ORDER BY t_min,dp_id"""
    for row in tap('https://archive.eso.org/tap_obs/sync', sql, 'dp_id'):
        inst = row['instrument_name']
        name = row['obs_collection']
        label = re.sub('[^A-Z0-9]', '', name.upper())
        key, title = next((v for prefix, v in ESO_PROGRAMS.items() if label.startswith(prefix)),
                          ('eso-' + inst.lower(), 'ESO ' + inst))
        band = row['filter'].strip()
        if not red(band):
            continue
        if key == 'kids' and band in ('i1', 'i2'):
            band = 'i'
        start, end = number(row['t_min']), number(row['t_max'])
        sub = row['dataproduct_subtype'].lower()
        if re.search('weight|mask|error|variance|confidence|coverage|catalog|preview|difference', sub):
            continue
        kind = 'exposure' if row['calib_level'] == '2' else 'visit stack'
        if (not start or not end or end-start >= 1 or re.search(r'deep|multi.epoch|coadd', sub)):
            kind = 'coadd'
        identifier = row['obs_publisher_did'] or ('ivo://eso.org/ID?' + row['dp_id'])
        url = query('https://dataportal.eso.org/dataPortal/soda/sync', ID=identifier, CIRCLE=circle(field))
        yield Visit(key, title, band, start, end, row['dp_id'], f'ESO · {inst} · {name}',
                    (url,), kind=kind, channel=inst)


def mast(field):
    request = dict(service='Mast.Caom.Cone', params=dict(ra=field.ra, dec=field.dec, radius=radius(field)),
                   format='json', page=1, pagesize=2500)
    with requests.post('https://mast.stsci.edu/api/v0/invoke', data={'request': json.dumps(request)},
                       timeout=(7, 24), stream=True) as reply:
        reply.raise_for_status()
        buf = bytearray()
        for chunk in reply.iter_content(65536):
            buf.extend(chunk)
            if len(buf) > 16_000_000:
                raise ValueError('Large MAST observation list')
        result = json.loads(buf)
    if result.get('status') != 'COMPLETE':
        raise ValueError('Incomplete MAST observation list')
    now = Time.now().mjd
    for row in result['data']:
        collection = row.get('obs_collection')
        if (collection not in ('HST', 'JWST', 'HLSP') or row.get('dataproduct_type') != 'image'
                or row.get('dataRights') != 'PUBLIC' or (number(row.get('t_obs_release')) or math.inf) > now
                or (number(row.get('calib_level')) or 0) < 2):
            continue
        inst = row.get('instrument_name') or ''
        if not inst.upper().startswith(('ACS', 'WFC3', 'NICMOS', 'NIRCAM', 'NIRISS')):
            continue
        uri = row.get('dataURL') or ''
        if not uri.startswith('mast:') or not uri.lower().endswith('.fits'):
            continue
        filters = [b.strip() for b in (row.get('filters') or '').split(';') if b.strip() and not b.startswith('CLEAR')]
        if len(filters) != 1 or not re.fullmatch(r'F\d{3}[A-Z]+', filters[0]) or not red(filters[0]):
            continue
        if collection == 'HLSP':
            if 'jades' not in uri.lower():
                continue
            key, title = 'jades', 'JADES'
        else:
            key, title = collection.lower(), collection
        start, end = number(row.get('t_min')), number(row.get('t_max'))
        kind = 'coadd'
        if collection != 'HLSP' and start and end and 0 <= end-start < 1:
            kind = 'exposure' if uri.lower().endswith(('_flt.fits', '_flc.fits', '_cal.fits')) else 'visit stack'
        url = query('https://mast.stsci.edu/api/v0.1/Download/file', uri=uri)
        yield Visit(key, title, filters[0], start, end, uri, 'MAST · ' + inst,
                    (url,), kind=kind, channel=inst)


def searches(field, extended=False):
    """The normal gallery checks the primary public time series automatically."""
    dec = field.dec
    if dec > -42:
        yield 'ukidss', 'UKIDSS WFCAM', widefield.ukidss
    if -15 < dec < 65:
        yield 'uhs', 'UHS DR3', partial(widefield.native, database='UHSDR3')
    if dec < 17:
        yield 'sky', 'SkyMapper DR4', skymapper
    yield 'omm', 'CADC CPAPIR', partial(cadc, omm=True)
    yield 'cfht', 'CADC CFHT, Subaru and Gemini', cadc
    for coll in ('full','sixxfull','calibration'):
        yield 'mass-'+coll, '2MASS '+coll, partial(irsa, scans=['twomass_'+coll])
    if dec < 35:
        yield 'eso', 'ESO public imaging', eso
        yield 'vhsvsa', 'VHS DR7', partial(widefield.native, database='VHSDR7')
    for collection, (key, title) in NOIR.items():
        if dec > 40 and not extended:
            continue
        if collection == 'splus_dr1' and abs(dec) > 2:
            continue
        if collection == 'smash_dr2' and dec > -35:
            continue
        if collection == 'des_dr2_se' and dec > 10:
            continue
        if collection == 'decaps_dr2' and abs(float(field.sky[100, 100].galactic.b.deg)) > 15:
            continue
        yield collection, 'NOIRLab ' + title, partial(noirlab, collection=collection)
    if dec >= -40:
        yield 'ptf', 'PTF / iPTF', ptf
    yield 'euclid', 'Euclid frames', partial(irsa, euclid=True)
    yield 'mast', 'HST and JWST', mast
    if dec > -12 and abs(float(field.sky[100, 100].galactic.b.deg)) < 7:
        yield 'igaps', 'IGAPS', igaps
    if dec > -10:
        yield 'jpas', 'J-PAS EDR', partial(cefca, release='jpas-edr')
        if 210 < field.ra < 220 and 49 < dec < 56:
            yield 'minijpas', 'miniJPAS', partial(cefca, release='minijpas-pdr201912')
    # Small programmes have targeted fields. The complete optional search
    # also covers unusual edge fields outside these fast discovery bounds.
    auto = set()
    if dec > -42:
        auto.add('UKIDSSDR11PLUS')
    if -82 < dec < -52 and (field.ra < 110 or field.ra > 345):
        auto.add('VMCDR5')
    if dec < 0 and abs(float(field.sky[100, 100].galactic.b.deg)) < 14:
        auto.add('VVVDR5')
    if 148 < field.ra < 152 and 0 < dec < 4:
        auto.add('ULTRAVISTADR4')
    if -42 < dec < 5 and any(abs(field.ra-r)<4 and abs(dec-d)<4
                              for r,d in ((36,-5),(53,-28),(8,-43))):
        auto.add('VIDEODR5')
    if -40 < dec < 6 and (field.ra > 325 or field.ra < 58 or 125 < field.ra < 230):
        auto.add('VIKINGDR5')
    if extended:
        for release in ('jpas-edr', 'jplus-dr4'):
            yield release+'-visits', release+' exposures', partial(cefca, release=release, reduced=True)
    for database, (_, title) in {**widefield.VISTA, **widefield.WFCAM}.items():
        if database in ('VHSDR7', 'UHSDR3') or not (extended or database in auto):
            continue
        yield 'detector-' + database.lower(), title, partial(widefield.native, database=database)


def igaps(field):
    # IGAPS provides a public form and compressed CCD frames, without a SIA
    # endpoint. Parse its result table and construct only canonical run URLs.
    from html import unescape
    params = dict(qtype='eq', ra=field.ra, dec=field.dec, region='point',
                  r_u='on', r_i='on', halpha='on', i='on')
    html = fetch('http://www.igapsimages.org/images/image-query.php', params,
                 timeout=14, attempts=1).decode('utf-8', errors='replace')
    if 'run<br>number' not in html and not re.search('no (results|images|frames)', html, re.I):
        raise ValueError('Unrecognized IGAPS image table')
    for line in re.findall(r'<tr[^>]*>(.*?)</tr>', html, flags=re.S | re.I):
        cols = [unescape(re.sub('<[^>]+>', '', text)).strip()
                for text in re.findall(r'<td[^>]*>(.*?)</td>', line, flags=re.S | re.I)]
        if len(cols)<9 or not re.fullmatch(r'\d{6,7}', cols[0]) or not re.fullmatch('[1-4]', cols[1]):
            continue
        run, chip, filt, date = cols[:4]
        band = {'ri': 'r', 'ru': 'r', 'i': 'i', 'Hα': 'Hα'}.get(filt)
        if not band or cols[7] == 'D':
            continue
        name = f'r{run}-{chip}.fits.fz'
        if name not in line:
            continue
        url = 'http://www.igapsimages.org/data/images/r' + run[:3] + '/' + name
        start = float(Time(date).mjd)
        yield Visit('iphas', 'IPHAS / IGAPS', band, start, start, name,
                    'IGAPS · INT WFC · ' + ('UVEX' if filt == 'ru' else 'IPHAS'),
                    (url,), preference=(0 if cols[8]=='Yes' else 4) + (number(cols[5]) or 5))


def cefca(field, release, reduced=False):
    base = 'https://archive.cefca.es/catalogues/vo/siap/' + release + ('/reduced' if reduced else '')
    key, title = {'jpas-edr': ('jpas', 'J-PAS EDR'), 'minijpas-pdr201912': ('minijpas', 'miniJPAS'),
                  'jplus-dr4': ('jplus', 'J-PLUS DR4')}[release]
    for r in votable(fetch(base, sia_params(field), timeout=20, attempts=1)):
        if not r['url'].startswith(base + '/get_fits') or r['format'] != 'image/fits':
            continue
        band = r['bandpass']
        if band not in ('zSDSS', 'iSDSS', 'rSDSS') and not re.fullmatch(r'J0[6789]\d{2}', band):
            continue
        # Individual JPCam CCDs are large. Download these only during the
        # expanded search and limit to the broad bands and red reference bands.
        if reduced:
            if band.startswith('J') and band not in ('J0860', 'J0861', 'J0900'):
                continue
            if not r['image_mjdateobs'] or (number(r.get('image_filesize')) or 0)>140_000_000:
                continue
        elif ' FITS cutout' not in r['name']:
            continue
        rank = {'iSDSS': 0, 'zSDSS': 1, 'J0861': 2, 'J0860': 2, 'J0900': 3, 'rSDSS': 4}.get(band, 5)
        dt = number(r['image_mjdateobs']) if reduced else None
        yield Visit(key, title, band, dt, dt, r['name'].split(' FITS')[0],
                    'CEFCA · ' + r['telescope_instrument'], (r['url'],),
                    kind='exposure' if reduced else 'coadd', preference=rank)
