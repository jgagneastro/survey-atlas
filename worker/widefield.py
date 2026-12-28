"""UKIRT/WFCAM and VISTA/VIRCAM public detector cutouts."""
from html.parser import HTMLParser
import math
import re
import secrets
from urllib.parse import parse_qs, urlsplit

from astropy.wcs import WCS
import numpy as np
import requests

from archive_tables import csv_rows, query, sia_params, tap, votable
from core import fetch
from observations import Visit, radius


def cutout(field, filename, mfid, ext, band, x, y, nx, ny, scale, database):
    """WSA/VSA database extensions include the primary. CGI numbers start at detector 1."""
    vista = database.startswith(('V', 'ULTRA'))
    root = 'vsa.roe.ac.uk' if vista else 'surveys.roe.ac.uk/wsa'
    filename = filename.split(':')[-1]
    if not re.fullmatch(r'/disk[\w./-]+\.fits?', filename) or '..' in filename:
        return None
    if not (1 <= x <= nx and 1 <= y <= ny and 0.05 < scale < 1.5):
        return None
    if min(x, y, nx-x, ny-y) * scale < field.radius * .45:
        return None  # even an otherwise perfect detector cannot cover 78%
    pad = int(math.ceil((field.radius * 1.5 + 7) / scale))
    lx, hx = max(1, round(x) - pad), min(nx, round(x) + pad)
    ly, hy = max(1, round(y) - pad), min(ny, round(y) + pad)
    # The CGI caches a result by uniq alone, including across different chips.
    nonce = '_'.join(str(secrets.randbelow(10**6)) for _ in range(5))
    return query(f'http://{root}/cgi-bin/getFImage.cgi', file=filename, mfid=int(mfid),
                 extNo=int(ext)-1, lx=lx, hx=hx, ly=ly, hy=hy, rf=0, flip=0, uniq=nonce,
                 xpos=round(x-lx+1, 2), ypos=round(y-ly+1, 2), band=band, ra=field.ra, dec=field.dec,
                 database=database)


def ukidss(field):
    data = fetch('http://wfaudata.roe.ac.uk/ukidssdr11-siap/',
                 dict(**sia_params(field), DISPLAY='VOTable'), timeout=18, attempts=1)
    for row in votable(data):
        prog = re.search(r'/UKIDSS/(LAS|GCS|GPS|DXS|UDS)', row['title'], re.I)
        ref = urlsplit(row['reference'])
        if not prog or ref.hostname != 'surveys.roe.ac.uk' or row['instrument'] != 'WFCAM':
            continue
        program = prog[1].upper()
        params = parse_qs(ref.query)
        file, ext = params['file'][0], int(params['extNum'][0])
        name = file.split('/')[-1]
        deep = '_dp_' in name or '_mos.' in name
        date = None if deep else float(row['mjd_time'])
        if not deep and not re.fullmatch(r'w\d{8}_\d+(_sf)?_st.fit', name):
            continue
        # SIAP reference values are rounded. Only use them to request a padded
        # rectangle. The actual image header supplies the final celestial WCS.
        w = WCS(naxis=2)
        w.wcs.crval = np.fromstring(row['sf_refvalue'], sep=' ')
        w.wcs.crpix = np.fromstring(row['sf_refpixel'], sep=' ')
        w.wcs.cd = np.fromstring(row['cdmatrix'], sep=' ').reshape(2, 2)
        w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
        x, y = w.all_world2pix(field.ra, field.dec, 1)
        nx, ny = map(int, row['naxis'].split())
        scale = float(row['scale'].split()[0]) * 3600
        band = row['bandpass']
        url = cutout(field, file, row['obsid'], ext, band, float(x), float(y),
                     nx, ny, scale, 'UKIDSSDR11PLUSUDSONLY' if program == 'UDS' else 'UKIDSSDR11PLUS')
        if not url:
            continue
        clearance = min(x, y, nx-x, ny-y) * scale
        urls = (url,) if int(row['filesize']) > 75_000_000 else (url, row['reference'])
        yield Visit('ukidss-' + program.lower(), 'UKIDSS ' + program, band, date, date,
                    name, 'WSA · WFCAM · ' + row['title'], urls,
                    kind='coadd' if deep else 'visit stack', detector=ext-1,
                    preference=(0 if (program, band) in (('LAS', 'J'), ('GCS', 'K'), ('GPS', 'K')) else 1)
                    - min(1., clearance / field.radius))


VISTA = {
    'VHSDR7': ('vhs', 'VISTA VHS'), 'VIKINGDR5': ('viking', 'VISTA VIKING'),
    'VVVDR5': ('vvv', 'VISTA VVV'), 'VMCDR5': ('vmc', 'VISTA VMC'),
    'VIDEODR5': ('video', 'VISTA VIDEO'), 'ULTRAVISTADR4': ('ultravista', 'UltraVISTA'),
}
WFCAM = {'UHSDR3': ('uhs', 'UHS DR3'), 'UKIDSSDR11PLUS': ('ukidss', 'UKIDSS'),
         'WFCAMCAL08B': ('wfcam-cal', 'WFCAM calibration'),
         'TRANSIT': ('wfcam-transit', 'WFCAM transit'),
         'WFCAMOPENTIME': ('wfcam-open', 'WFCAM open time')}


class Links(HTMLParser):
    link = None

    def handle_starttag(self, tag, attrs):
        href = dict(attrs).get('href', '')
        if tag == 'a' and urlsplit(href).hostname == 'wsa.roe.ac.uk' and '.csv' in href:
            self.link = href


def legacy(database, sql):
    # The small legacy collections have no working CurrentAstrometry TAP view.
    data = dict(formaction='freeform', database=database, sqlstmt=sql, format='CSV',
                compress='NONE', rows='1', timeout='30', emailAddress='')
    with requests.post('http://wsa.roe.ac.uk:8080/wsa/WSASQL', data=data, timeout=(6, 32)) as r:
        r.raise_for_status()
        parser = Links()
        parser.feed(r.text)
        if not parser.link or 'QUERY FINISHED' not in r.text:
            raise ValueError('Incomplete WFCAM query')
    return csv_rows(fetch(parser.link, timeout=18, attempts=1), 'frame_id')


def detector(row, field):
    w = WCS(naxis=2)
    w.wcs.ctype = [row['ctypex'], row['ctypey']]
    w.wcs.crval = [float(row['crvalx']), float(row['crvaly'])]
    w.wcs.crpix = [float(row['crpixx']), float(row['crpixy'])]
    w.wcs.cd = np.array([[row['cd11'], row['cd12']], [row['cd21'], row['cd22']]], dtype=float)
    if 'ZPN' in row['ctypex']:
        w.wcs.set_pv([(2, i, float(row['pv2'+str(i)])) for i in (1, 2, 3)])
    x, y = w.all_world2pix(field.ra, field.dec, 1)
    return float(x), float(y), math.sqrt(abs(np.linalg.det(w.wcs.cd))) * 3600


def native(field, database):
    vista = database in VISTA
    key, title = (VISTA if vista else WFCAM)[database]
    use_legacy = database in ('WFCAMCAL08B', 'TRANSIT', 'WFCAMOPENTIME')
    prefix = '' if use_legacy else database + '.'
    # Use coarse bins for the legacy job-list service. Do not include a
    # target name, ID, or its precise coordinates in a public query result.
    pad = .17 + radius(field)
    lo, hi = max(-90, field.dec-pad), min(90, field.dec+pad)
    dr = min(180, pad / max(1e-6, math.cos(math.radians(max(abs(lo), abs(hi))))))
    ra1, ra2 = field.ra-dr, field.ra+dr
    if use_legacy:
        ra1, lo = math.floor(ra1*2)/2, math.floor(lo*2)/2
        ra2, hi = math.ceil(ra2*2)/2, math.ceil(hi*2)/2
    if ra2-ra1 >= 360:
        ra = 'a.centralRa BETWEEN 0 AND 360'
    elif ra1 < 0 or ra2 >= 360:
        ra = f'(a.centralRa >= {ra1%360:.7f} OR a.centralRa <= {ra2%360:.7f})'
    else:
        ra = f'a.centralRa BETWEEN {ra1:.7f} AND {ra2:.7f}'
    sql = f"""SELECT TOP 2000 m.multiframeID AS frame_id,m.fileName,m.mjdObs,m.filterName,
        m.project,m.frameType,a.extNum AS detector_id,d.axis1Length,d.axis2Length,
        a.cTypeX,a.cTypeY,a.crValX,a.crValY,a.crPixX,a.crPixY,a.cd11,a.cd12,a.cd21,a.cd22,
        a.pv21,a.pv22,a.pv23 FROM {prefix}CurrentAstrometry AS a
        JOIN {prefix}Multiframe AS m ON m.multiframeID=a.multiframeID
        JOIN {prefix}MultiframeDetector AS d ON d.multiframeID=a.multiframeID AND d.extNum=a.extNum
        WHERE {ra} AND a.centralDec BETWEEN {lo:.7f} AND {hi:.7f} AND m.obstype='OBJECT'
        AND m.deprecated=0 AND m.frameType='normal' AND d.deprecated=0 ORDER BY frame_id,detector_id"""
    server = 'vsa' if vista else 'wsa'
    rows = legacy(database, sql) if use_legacy else tap(f'http://tap.roe.ac.uk/{server}/sync', sql, 'frame_id')
    seen = set()
    for row in rows:
        name = row['filename'].split('/')[-1]
        if not re.fullmatch(r'[wv]\d{8}_\d+\.fits?', name) or name in seen:
            continue
        try:
            x, y, scale = detector(row, field)
            nx, ny = int(row['axis1length']), int(row['axis2length'])
            ext = int(row['detector_id'])
            date = float(row['mjdobs'])
            band = row['filtername']
            url = cutout(field, row['filename'], row['frame_id'], ext, band, x, y, nx, ny, scale, database)
        except (ValueError, TypeError, OverflowError):
            continue
        if not url:
            continue
        if database == 'UKIDSSDR11PLUS':
            prog = re.search(r'/(LAS|GCS|GPS|DXS|UDS)', row['project'], re.I)
            if not prog:
                continue
            key, title = 'ukidss-' + prog[1].lower(), 'UKIDSS ' + prog[1].upper()
        urls = (url,)
        if not vista:
            urls += (query('http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi',
                           file=row['filename'], mfid=int(row['frame_id']), database=database),)
        seen.add(name)
        credit = ('VSA · VIRCAM' if vista else 'WSA · WFCAM') + f' · {database} · {row["project"]}'
        yield Visit(key, title, band, date, date, name, credit, urls, detector=ext-1,
                    preference=1-min(x, y, nx-x, ny-y)/max(nx, ny))
