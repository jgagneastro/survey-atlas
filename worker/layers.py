"""Curated single-filter HiPS. Mosaic dates never establish independent visits."""

from core import NoImage, get_json, render

# Priority for a fast preview, followed by additional inspector choices.
GROUPS = {}
PRODUCTS = {}
COLOURS = {}


def group(key, title, folder, bands, colour=None, epoch="Survey mosaic"):
    GROUPS[key] = (title, epoch)
    if isinstance(bands, str):
        bands = {name: name for name in bands.split()}
    for band, path in bands.items():
        PRODUCTS[folder + path] = (key, band)
    if colour:
        COLOURS[folder + colour] = key


group('skymapper', 'SkyMapper DR4', 'CDS/P/Skymapper/DR4/', 'i r g', 'color')
group('denis', 'DENIS', 'CDS/P/DENIS/', 'I', epoch='1995–2001 · mosaic')
group('cpapir', 'CPAPIR', 'CDS/P/OMM/', {'Mixed filters': 'omm'}, epoch='OMM mosaic · date unavailable')
group('viking', 'VISTA VIKING', 'CDS/P/VISTA/VIKING/',
      {'Ks': 'K', 'H': 'H', 'J': 'J', 'Y': 'Y', 'Z': 'Z'})
group('ukidss-las', 'UKIDSS LAS', 'wfau.roe.ac.uk/P/UKIDSS/LAS/', 'J1 J2 K H Y')
group('ukidss-gcs', 'UKIDSS GCS', 'wfau.roe.ac.uk/P/UKIDSS/GCS/', 'K1 K2 H J Y Z')
group('vhs', 'VISTA VHS', 'wfau.roe.ac.uk/P/VISTA/VHS/',
      {'Ks': 'K', 'J': 'J', 'H': 'H', 'Y': 'Y'})
group('2mass6x', '2MASS 6×', 'CDS/P/2MASS6X/', {'Ks': 'K', 'H': 'H', 'J': 'J'}, 'color')
group('hscla', 'Subaru HSCLA', 'CDS/P/HSCLA/2016/', 'y z i r g', epoch='HSCLA 2016 mosaic')
group('vvv', 'VISTA VVV', 'CDS/P/VISTA/VVV/DR4/',
      {'H (bulge)': 'H/Bulge', 'H (disk)': 'H/Disk', 'J': 'J', 'Y': 'Y', 'Z': 'Z'}, 'ColorJYZ')
group('ultravista', 'UltraVISTA', 'CDS/P/ULTRAVISTA/', 'Ks H J Y NB118', 'color/KsJY')
group('visions', 'VISIONS', 'CDS/P/VISIONS/DR2/', 'Ks H J', 'color')
group('iphas', 'IPHAS / IGAPS', 'CDS/P/IPHAS/DR2/', {'i': 'i', 'r': 'r', 'Hα': 'halpha'})
group('vphas', 'VPHAS+ DR4', 'CDS/P/VPHAS/DR4/',
      {'i': 'i', 'r': 'r', 'Hα': 'Halpha', 'g': 'g', 'u': 'u'}, 'color')
group('decaps2', 'DECaPS DR2', 'CDS/P/DECaPS/DR2/', 'Y z i r g', 'color')
group('galacticnucleus', 'GALACTICNUCLEUS', 'CDS/P/GALACTICNUCLEUS/DR1/', 'Ks H J', 'color')
group('eros', 'EROS', 'CDS/P/EROS/', 'red blue', 'color')
group('matlas', 'MATLAS', 'CDS/P/MATLAS/', 'i r g', 'color')
group('fds', 'Fornax Deep Survey', 'CDS/P/FDS/DR1/', 'i r g u', 'color')
group('shs', 'SuperCOSMOS Hα', 'CDS/P/', {'Hα': 'SHS'})
group('ast3', 'AST3-II DR1', 'CDS/P/AST3II/', {'i': 'DR1', 'i deep': 'DR1/deep'})
group('hst', 'Hubble', 'CDS/P/HST/', 'H J Y SDSSz I R Halpha')
group('jwst', 'JWST NIRCam', 'CDS/P/JWST/', 'F200W F150W F115W F210M F212N F444W F480M')
group('cosmos-web', 'COSMOS-Web', 'CDS/P/COSMOS-Web/DR1/',
      {'F150W': 'NIRCam/F150W', 'F115W': 'NIRCam/F115W', 'F277W': 'NIRCam/F277W',
       'F444W': 'NIRCam/F444W', 'F814W': 'HST/ACS/F814W'}, 'NIRCam/color')
group('suprime', 'Subaru Suprime-Cam', 'jvo/P/spcam/',
      'W-A-Y W-S-Z+ W-S-I+ W-C-IC W-S-R+ W-C-RC W-S-ZB W-S-ZR')
group('ks4', 'KMTNet KS4 DR1', 'SNU/P/KS4/DR1/', 'I R V B', 'colorBVI')
COLOURS['CEFCA/j-plus/J-PLUS-DR4/P'] = 'jplus'
COLOURS['CEFCA/minijpas/MINIJ-PAS-PDR201912/P'] = 'minijpas'
COLOURS['CDS/P/KiDS/DR5/color-gri'] = 'kids'
COLOURS['CDS/P/Skymapper-color-IRG'] = 'skymapper'


def scale_arcsec(row):
    # Some registry values (e.g. 0.229 on a 512-pixel order-10 survey)
    # cannot be degrees/pixel. The HEALPix pixel area independently fixes it.
    try:
        order = int(row['hips_order'])
        width = int(row.get('hips_tile_width') or 512)
        geometric = 3600 * 58.6323 / (width * 2 ** order) if 0 <= order <= 30 and width > 0 else None
    except (KeyError, TypeError, ValueError):
        geometric = None
    try:
        stated = 3600 * float(row.get('hips_pixel_scale') or 0)
    except (TypeError, ValueError):
        stated = 0
    if geometric and not .5 * geometric <= stated <= 2 * geometric:
        return geometric
    return stated if stated > 0 else float('inf')


def select(rows):
    available = {r['ID'] for r in rows if r.get('ID') in PRODUCTS and scale_arcsec(r) <= 8}
    selected = {}
    for ident, (key, band) in PRODUCTS.items():
        if ident in available:
            selected.setdefault(key, {})[band] = ident
    return selected


def options(field, key):
    doc = get_json(field.folder / 'footprints-v2.json') or {}
    return doc.get('bands', {}).get(key, {})


def preview(field, key, ids):
    from details import one_band
    title, epoch = GROUPS[key]
    error = None
    for band, ident in ids.items():
        try:
            image, fmt = one_band(field, ident)
            note = 'Single-band FITS' if fmt == 'fits' else 'Archive preview'
            if key == 'cpapir':
                note = 'Filter and date are unavailable for this mosaic'
            return dict(render(field, key, title, [image], band, [epoch], ident, note=note),
                        product_kind='layer')
        except NoImage:
            continue
        except Exception as exc:
            error = exc
    raise error or NoImage('No usable pixels at the field centre')
