"""Native archive visits on one fixed, north-up finder grid."""
from collections import defaultdict
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
from io import BytesIO
from itertools import chain
import gzip
import re
import time
from urllib.parse import urlsplit

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

import cache_optical_finders as optical
from range_cutout import remote_fits_cutout
from core import NoImage, celestial_units, composites, fetch, get_json, interval, iso, put_json, render, write


@dataclass(frozen=True)
class Visit:
    key: str
    title: str
    band: str
    start: float | None
    end: float | None
    uid: str                         # physical image, independent of cutout URL
    credit: str                      # includes instrument/site and release
    urls: tuple
    kind: str = 'exposure'
    detector: int | None = None
    preference: float = 0
    channel: str = ''                # additional constraint for non-identical filters

    @property
    def dated(self):
        return (self.kind in ('exposure', 'visit stack', 'scan') and
                self.start is not None and self.end is not None and
                30000 < self.start <= self.end < 100000 and self.end - self.start < 1)

    @property
    def date(self):
        if self.kind == 'coadd':
            return 'Deep stack'
        return interval([iso(x) for x in (self.start, self.end) if x is not None])

    @property
    def info(self):
        return f'{self.credit} · {self.kind} · {self.uid}'


def track(field, mjd):
    """Predicted x/y offsets in display pixels (east left, north up)."""
    t = field.target
    if any(t.get(k) is None for k in ('pmra', 'pmdec', 'epoch')) or mjd is None:
        return np.zeros(2)
    years = 2000 + (mjd - 51544.5) / 365.25 - float(t['epoch'])
    return -np.array([t['pmra'], t['pmdec']], float) * years / (1000 * field.width / 200)


def radius(field):
    # Search the moving target's full track, with a small pointing margin.
    excursion = max(np.linalg.norm(track(field, d)) for d in (49353., Time.now().mjd))
    return (4 + min(field.radius, excursion * field.width / 200)) / 3600


def validate(a):
    middle = a[95:106, 95:106]
    if (a.shape != (200, 200) or np.isfinite(a).mean() < .78 or
            np.isfinite(middle).mean() < .94 or not np.isfinite(a[98:102, 98:102]).all() or
            np.nanmax(middle) <= np.nanmin(middle) or np.nanpercentile(a, 99.5) <= np.nanpercentile(a, 10)):
        raise NoImage('Blank or incomplete detector footprint')
    return a


def date_of(header):
    for k in ('MJD-OBS', 'MJDOBS', 'EXPSTART', 'MJD_OBS', 'MJD-STR'):
        try:
            v = float(header[k])
            if 30000 < v < 100000:
                return v
        except (TypeError, KeyError, ValueError):
            pass
    for k in ('DATE-OBS', 'DATE_OBS'):
        if header.get(k):
            try:
                return float(Time(str(header[k]).strip(), scale='utc').mjd)
            except ValueError:
                pass


def science(raw, sky, visit):
    """Check every science detector. Reject DQ, uncertainty and weight planes."""
    if raw.startswith(b'\x1f\x8b'):
        with gzip.GzipFile(fileobj=BytesIO(raw)) as stream:
            raw = stream.read(80_000_001)
        if len(raw) > 80_000_000:
            raise ValueError('Expanded cutout exceeds size limit')
    with fits.open(BytesIO(raw), memmap=False) as hdus:
        primary = hdus[0].header
        for index, h in enumerate(hdus):
            cube = visit.key == 'wircam' and h.header.get('NAXIS') == 3
            if (not cube and h.header.get('NAXIS') != 2) or isinstance(h, (fits.BinTableHDU, fits.TableHDU)):
                continue
            if re.search(r'^(DQ|MASK|WEIGHT|WHT|ERR|VAR|SIGMA|CTX|AREA|BPM|FLAGS|CONTEXT|CONF|UNCERT)', h.name, re.I):
                continue
            if visit.detector and len(hdus) > 2 and visit.detector != index:
                continue
            header = primary.copy()
            header.extend(h.header, update=True)
            celestial_units(header)
            if not header.get('CTYPE1'):
                continue
            try:
                w = WCS(header, fobj=hdus, naxis=2).celestial
                if not w.has_celestial:
                    continue
                x, y = w.world_to_pixel(sky)
                ny, nx = h.shape[-2:]
                if not (0 <= x[100, 100] < nx and 0 <= y[100, 100] < ny):
                    continue
                # Microdither cubes represent a single visit. Keep the first
                # science plane on the native WCS without averaging offsets.
                data = h.data[0] if cube else h.data
                image = map_coordinates(np.asarray(data, dtype='float32'), [y, x],
                                        order=1, mode='constant', cval=np.nan)
                validate(image)
            except (ValueError, IndexError, NoImage, RuntimeError):
                continue
            if visit.dated:
                if visit.key in ('decam', 'decaps2', 'smash', 'delve', 'des'):
                    actual = str(header.get('FILTER', '')).strip().split()
                    if (not actual or actual[0] != visit.band or header.get('NCOMBINE', 1) != 1 or
                            str(header.get('PROCTYPE', '')).lower() in ('stack', 'coadd')):
                        raise NoImage('Not a single matching DECam exposure')
                observed = date_of(header)
                if visit.key == 'iphas' and observed is not None:
                    if int(observed) != int(visit.start):
                        raise NoImage('IGAPS observation date mismatch')
                elif observed is not None and not visit.start - 1/1440 <= observed <= visit.end + 1/1440:
                    # Date-only FITS keywords are rounded down to midnight UTC.
                    if observed != int(visit.start):
                        raise NoImage('FITS and archive dates disagree')
                if visit.key.startswith(('uhs', 'ukidss-', 'wfcam', 'cpapir', 'skymapper', 'vista-')):
                    filt = str(header.get('FILTER', '')).strip().casefold()
                    if filt and filt.split()[0] != visit.band.casefold():
                        raise NoImage('FITS filter disagrees with archive')
            return image
    raise NoImage('No science detector covers this field')


ARCHIVE_HOSTS = {
    'surveys.roe.ac.uk', 'wsa.roe.ac.uk', 'vsa.roe.ac.uk', 'horus.roe.ac.uk',
    'ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca', 'api.skymapper.nci.org.au',
    'datalab.noirlab.edu', 'irsa.ipac.caltech.edu', 'irsacloud.ipac.caltech.edu',
    'dataportal.eso.org', 'mast.stsci.edu', 'archive.cefca.es', 'www.igapsimages.org',
}


def plane_path(field, visit):
    token = sha256(repr((visit.uid, visit.band, visit.start, field.ra, field.dec, field.width)).encode()).hexdigest()
    return field.folder / 'observations' / 'pixels' / (token + '.npy')


def pixels(field, visit):
    path = plane_path(field, visit)
    if path.is_file():
        try:
            return validate(np.load(path, allow_pickle=False))
        except (ValueError, OSError, NoImage, EOFError):
            pass
    sky = field.sky
    failure = None
    for url in visit.urls:
        parts = urlsplit(url)
        if (parts.hostname not in ARCHIVE_HOSTS or parts.username or
                not (parts.scheme == 'https' or parts.scheme == 'http' and (parts.hostname.endswith('.roe.ac.uk') or parts.hostname == 'www.igapsimages.org'))):
            raise ValueError('Unexpected science product host')
        try:
            limit = 75_000_000 if parts.hostname.endswith('.roe.ac.uk') or '/data/pub/' in url else 32_000_000
            if parts.hostname in ('mast.stsci.edu', 'archive.cefca.es'):
                limit = 140_000_000
            if visit.key == 'cpapir' and url.startswith('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/OMM/'):
                try:
                    hdu = remote_fits_cutout(url, field.ra, field.dec, field.width*1.45/60, compact=True)
                    payload = BytesIO()
                    hdu.writeto(payload)
                    raw = payload.getvalue()
                except (ValueError, KeyError, RuntimeError, OSError):
                    raw = fetch(url, timeout=12, limit=18_000_000, attempts=1)
            else:
                raw = fetch(url, timeout=18, limit=limit, attempts=1)
            plane = science(raw, sky, visit)
            buf = BytesIO()
            np.save(buf, plane.astype('float32'), allow_pickle=False)
            write(path, buf.getvalue())
            return plane
        except NoImage:
            # A larger file cannot restore missing detector coverage.
            raise
        except Exception as exc:
            failure = exc
    raise failure or NoImage('No public image URL')


def grouped(rows):
    bands = defaultdict(list)
    for row in rows:
        bands[row.band, row.channel].append(row)
    return bands


def pairs(rows):
    """Order by time span with alternatives at both ends, using linear space."""
    plans = []
    for group in grouped(rows).values():
        candidates = sorted((r for r in group if r.dated), key=lambda r: (r.start, r.preference))
        if len(candidates) < 2:
            continue
        # A night with hundreds of dithers must not crowd out the next date.
        by_day = defaultdict(list)
        for r in candidates:
            by_day[int(r.start)].append(r)
        days = list(by_day)
        if len(days) < 2:
            continue
        first = list(chain.from_iterable(sorted(by_day[d], key=lambda v: v.preference)[:2] for d in days[:4]))
        last = list(chain.from_iterable(sorted(by_day[d], key=lambda v: v.preference)[:2] for d in days[:-5:-1]))
        for a in first:
            for b in last:
                if a.uid == b.uid or b.start - a.end < 1 or int(b.start) <= int(a.end):
                    continue
                priority = -int(b.start - a.end), a.preference + b.preference
                plans.append((priority, a, b))
    return [(a, b) for _, a, b in sorted(plans, key=lambda p: p[0])]


def aligned(field, visits, planes):
    a, b = planes
    if np.array_equal(a, b, equal_nan=True):
        raise NoImage('Duplicate science pixels')
    def anchors(im, visit):
        points = optical.stars(im - np.nanmedian(im))
        return points[np.linalg.norm(points - track(field, visit.start), axis=1) > max(12, 2 / optical.SCALE)]
    p, q = [anchors(im, v) for im, v in zip(planes, visits)]
    fit = optical.register(p, q, max_shift=min(10, 2 / optical.SCALE))
    note = 'Archive WCS'
    if fit:
        scale, shift, _, fixed, rms = fit
        if rms > 1.5 or np.linalg.norm(shift) > 2 / optical.SCALE:
            raise NoImage('Inconsistent reference stars')
        b = optical.warp(b, scale, shift)
        gain = optical.display_gain(b, a, fixed)
        if gain and .01 < gain < 100:
            b = b * gain
        note = f'{len(fixed)} field stars · RMS {rms * optical.SCALE:.2f}″'
    common = np.isfinite(a) & np.isfinite(b)
    if common.mean() < .78:
        raise NoImage('Inadequate shared coverage')
    for v in visits:
        x, y = np.rint(track(field, v.start) + optical.CENTER).astype(int)
        if not (2 <= x < 198 and 2 <= y < 198):
            raise NoImage('Predicted position outside finder. Increase the radius.')
        if common[y-2:y+3, x-2:x+3].mean() < .92:
            raise NoImage('Coverage gap on proper-motion track')
    planes = [validate(np.where(common, plane, np.nan)) for plane in (a, b)]
    return planes, note


def comparison(field, rows, *, loader=pixels, fallback=True, max_reads=8):
    """Find the longest verified same-filter pair, or keep one validated image."""
    cache = {}
    errors = []
    started = time.monotonic()

    def load(v):
        if v not in cache:
            if len(cache) >= max_reads or time.monotonic() - started > 95:
                return None
            try:
                cache[v] = loader(field, v)
            except Exception as exc:
                errors.append(exc)
                cache[v] = None
        return cache[v]

    candidates = pairs(rows)
    for a, b in candidates:
        if load(a) is None or load(b) is None:
            continue
        try:
            planes, note = aligned(field, (a, b), (load(a), load(b)))
            source = ' ↔ '.join(dict.fromkeys((a.credit, b.credit)))
            card = render(field, a.key, a.title, composites([[p] for p in planes]), a.band,
                          [a.date, b.date], source, note=note)
            return dict(card, product_kind='visits', inputs=[asdict(a), asdict(b)],
                        baseline=b.start - a.end)
        except (NoImage, optical.NoCoverage, ValueError) as exc:
            errors.append(exc)
    if fallback:
        for v in sorted(rows, key=lambda r: (r.preference, r.band not in ('Ks', 'K', 'J', 'z', 'i'))):
            plane = load(v)
            if plane is None:
                continue
            try:
                card = render(field, v.key, v.title, composites([[plane]]), v.band, [v.date],
                              v.info, note='Archive WCS')
                if candidates and errors:
                    failed = any(not isinstance(e, NoImage) for e in errors)
                    reason = next((str(e) for e in errors if 'Increase the radius' in str(e)), None)
                    if reason or failed:
                        card['visit_issue'] = reason or 'Some repeat exposures could not be retrieved'
                return dict(card, product_kind='visits', inputs=[asdict(v)])
            except (NoImage, ValueError) as exc:
                errors.append(exc)
    raise next((e for e in errors if not isinstance(e, NoImage)), errors[0] if errors else NoImage('No independent visits'))


def index_path(field, archive):
    return field.folder / 'observations' / (archive + '.json')


def read_rows(field, key):
    rows = {}
    for path in sorted((field.folder / 'observations').glob('*.json')):
        for record in (get_json(path) or {}).get(key, []):
            v = Visit(**{**record, 'urls': tuple(record['urls'])})
            rows[v.uid, v.band] = v
    return list(rows.values())


def confirm_decam(field, entries):
    """Read bounded science cutouts when SIA omits dates for single exposures."""
    candidates = [v for v in entries if v.kind == 'check FITS']
    if not candidates:
        return entries
    verified = [v for v in entries if v.kind != 'check FITS']
    jobs = []
    for group in grouped(candidates).values():
        by_id = sorted(group, key=lambda v: v.uid)
        jobs.append(list(dict.fromkeys([by_id[0], by_id[-1], *by_id[1:3], *by_id[-3:-1]])))
    error = None
    deadline = time.monotonic() + 55
    for v in [g[i] for i in range(6) for g in jobs if len(g)>i][:12]:
        if time.monotonic() > deadline:
            break
        try:
            if urlsplit(v.urls[0]).hostname != 'datalab.noirlab.edu':
                raise ValueError('Unexpected DECam host')
            raw = fetch(v.urls[0], timeout=12, attempts=1)
            h = fits.getheader(BytesIO(raw))
            start = date_of(h)
            if not start or not h.get('EXPNUM') or not h.get('EXPTIME'):
                continue
            item = replace(v, start=start, end=start+float(h['EXPTIME'])/86400,
                           uid='DECam-' + str(int(h['EXPNUM'])), kind='exposure')
            plane = science(raw, field.sky, item)
            buf = BytesIO()
            np.save(buf, plane, allow_pickle=False)
            write(plane_path(field, item), buf.getvalue())
            verified.append(item)
        except Exception as exc:
            error = exc
    if not verified and error:
        raise error
    return verified


def index(field, archive, search, refresh):
    path = index_path(field, archive)
    if not refresh and path.exists() and time.time() - path.stat().st_mtime < 7 * 86400:
        cached = get_json(path)
        if cached is not None:
            return list(cached)
    groups = defaultdict(list)
    for v in confirm_decam(field, list(search(field))):
        groups[v.key].append(asdict(v))
    put_json(path, groups)
    return list(groups)


def timeline(field, rows, pair, *, loader=pixels, limit=6):
    """Add intermediate visits to the inspector without moving the reference grid."""
    if len(pair['epochs']) != 2:
        return pair
    a, b = [Visit(**{**item, 'urls': tuple(item['urls'])}) for item in pair['inputs']]
    # Pick observations distributed in time. Test alternate chips on failure.
    choices = [v for v in rows if v.dated and (v.band, v.channel) == (a.band, a.channel)
               and a.uid != v.uid != b.uid and v.start-a.end >= 1 and b.start-v.end >= 1]
    if not choices:
        return pair
    selected = [a, b]
    reference = loader(field, a)
    frames = {a: reference, b: aligned(field, (a, b), (reference, loader(field, b)))[0][1]}
    common = np.isfinite(frames[a]) & np.isfinite(frames[b])
    tries = 0
    deadline = time.monotonic() + 65
    while choices and len(selected) < limit and tries < limit and time.monotonic() < deadline:
        v = max(choices, key=lambda x: (min(abs(x.start-k.start) for k in selected), -x.preference))
        choices.remove(v)
        if any(v.uid == k.uid or max(v.start-k.end, k.start-v.end) < 1 for k in selected):
            continue
        tries += 1
        try:
            raw = loader(field, v)
            planes, _ = aligned(field, (a, v), (reference, raw))
            proposed = common & np.isfinite(planes[1])
            validate(np.where(proposed, reference, np.nan))
            if any(np.array_equal(planes[1], p, equal_nan=True) for p in frames.values()):
                continue
        except Exception:
            continue
        selected.append(v)
        frames[v] = planes[1]
        common = proposed
    if len(selected) == 2:
        return pair
    selected.sort(key=lambda v: v.start)
    planes = [[np.where(common, frames[v], np.nan)] for v in selected]
    try:
        card = render(field, a.key, a.title, composites(planes), a.band, [v.date for v in selected],
                      ' · '.join(dict.fromkeys(v.credit for v in selected)), note='Fixed sky grid')
    except (NoImage, optical.NoCoverage, ValueError):
        return pair
    return dict(card, product_kind='visits', inputs=[asdict(v) for v in selected],
                baseline=b.start-a.end)
