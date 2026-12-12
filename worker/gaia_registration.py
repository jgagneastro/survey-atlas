"""Local Gaia DR3 translations for NEO1 and NEO11-minus-NEO5 display products.

Residuals are on the native unWISE tile, in displayed x-right/y-down pixels.
Always exclude the current target's neighbourhood, including on cache hits.
"""
import csv
import json
import os
import re
import threading
import time
from functools import lru_cache
from io import BytesIO
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

import numpy as np
import requests
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

VERSION = "unwise-gaia-dr3-v1"
MAX_DISTANCE = 0.35  # degrees between target and calibration field center
MAS = 2750.0
VETTING = Path.home() / "Documents/Vetting/unWISE/Build/shared-color" / VERSION
_locks = [threading.Lock() for _ in range(67)]


class Unavailable(ValueError):
    """Insufficient evidence for a reliable translation."""


class Client:
    """The batch supplies its shared Archive for pacing across workers."""

    def __init__(self, archive=None, attempts=2):
        self.archive = archive
        self.attempts = attempts
        self.next_at = 0.0

    def get(self, url, params=None, limit=32 * 1024**2):
        for attempt in range(self.attempts):
            delay = 3 * 2**attempt
            if self.archive:
                self.archive.pace()
            else:
                time.sleep(max(0, self.next_at - time.monotonic()))
                self.next_at = time.monotonic() + 0.45
            try:
                endpoint = url if isinstance(url, str) else url[attempt % len(url)]
                with requests.get(
                    endpoint,
                    params=params,
                    stream=True,
                    timeout=(8, 45),
                    headers={"User-Agent": "SurveyAtlas-unWISE/1.3"},
                ) as response:
                    if response.status_code in (429, 503):
                        retry = response.headers.get("Retry-After", "")
                        delay = max(30, int(retry) if retry.isdigit() else 0)
                    response.raise_for_status()
                    data = bytearray()
                    for chunk in response.iter_content(131072):
                        data.extend(chunk)
                        if len(data) > limit:
                            raise Unavailable("oversize archive response")
                    return bytes(data)
            except requests.RequestException as exc:
                if self.archive:
                    self.archive.pause(delay)
                if attempt + 1 == self.attempts:
                    raise Unavailable(
                        f"{endpoint.split('/')[2]} {type(exc).__name__}"
                    ) from exc
                if not self.archive:
                    time.sleep(delay)

    def cutout(self, ra, dec, release, size):
        return self.get(
            "https://unwise.me/cutout_fits",
            dict(
                version=release,
                ra=f"{ra:.10f}",
                dec=f"{dec:.10f}",
                size=size,
                bands="12",
                file_img_m="on",
                file_invvar_m="on",
            ),
        )

    def gaia(self, ra, dec):
        sql = f"""SELECT TOP 30000 source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,
          parallax,phot_g_mean_mag,ruwe FROM gaiadr3.gaia_source
          WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},0.187))
          AND phot_g_mean_mag<19.8"""
        return self.get(
            (
                "https://gea.esac.esa.int/tap-server/tap/sync",
                "https://gaia.aip.de/tap/sync",
            ),
            dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
        )


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
    os.replace(f.name, path)


def exposure_table(folder, tile, band, client):
    path = folder / f"w{band}.npz"
    if path.exists():
        with np.load(path, allow_pickle=False) as z:
            return dict(z)
    url = f"https://unwise.me/data/neo11/unwise-coadds/fulldepth/{tile[:3]}/{tile}/unwise-{tile}-w{band}-frames.fits"
    with fits.open(
        BytesIO(client.get(url, limit=256 * 1024**2)), memmap=False
    ) as hdus:
        f = hdus[1].data
        keep = (f["included"] > 0) & (f["weight"] > 0)
        t = {k: f[k][keep].astype(float) for k in ("mjd", "ra", "dec", "pa", "weight")}
    if not keep.any() or not all(np.isfinite(a).all() for a in t.values()):
        raise Unavailable("invalid exposure table")
    blob = BytesIO()
    np.savez_compressed(blob, **t)
    save(path, blob.getvalue())
    return t


@lru_cache(maxsize=12)
def earth_grid(start, end):
    grid = np.arange(start - 1, end + 3, 2.0)
    xyz = get_body_barycentric(
        "earth", Time(grid, format="mjd", scale="tdb"), ephemeris="builtin"
    ).xyz.value
    return grid, xyz


def native_wcs(header):
    h = header.copy()
    h.remove("EPOCH", ignore_missing=True)
    if "RADESYS" not in h and "EQUINOX" not in h:
        h["RADESYS"] = "ICRS"
    return WCS(h, naxis=2)


def fits_xy(w, h, ra, dec):
    x, y = w.world_to_pixel_values(ra, dec)
    return np.stack((x, h - 1 - y), axis=-1)


def astrometric_epochs(t, dates, ra, dec):
    # Approximate release footprints using the included NEO11 frames and detector PAs.
    time = t["mjd"]
    grid, xyz = earth_grid(np.floor(time.min()), np.ceil(time.max()))
    earth = np.array([np.interp(time, grid, v) for v in xyz]).T
    pa = np.radians(t["pa"].astype(float))
    co = np.cos(pa)
    sn = np.sin(pa)
    d0 = np.radians(t["dec"])
    east0 = np.radians(t["ra"])
    years = (time - 57388.5) / 365.25
    emasks = [(time >= a - 0.01) & (time <= b + 0.01) for a, b in dates]
    results = []
    for alpha, delta in zip(np.radians(ra), np.radians(dec)):
        a = alpha - east0
        x = np.cos(delta) * np.sin(a)
        y = np.sin(delta) * np.cos(d0) - np.cos(delta) * np.sin(d0) * np.cos(a)
        mask = (
            np.maximum(np.abs(x * co - y * sn), np.abs(x * sn + y * co))
            * 206264.806
            / 2.75
            < 508
        )
        w = mask * t["weight"].astype(float)
        unit = np.array(
            [
                [-np.sin(alpha), np.cos(alpha), 0.0],
                [
                    -np.sin(delta) * np.cos(alpha),
                    -np.sin(delta) * np.sin(alpha),
                    np.cos(delta),
                ],
            ]
        )
        ep = []
        for m in emasks:
            wp = w * m
            if wp.sum() == 0:
                raise Unavailable("empty exposure window")
            wp = wp / wp.sum()
            ep.append([wp @ years, *(-(unit @ (wp @ earth)))])
        results.append(ep)
    return np.asarray(results)


def catalog(blob, w, h, width, dates, tables):
    lines = blob.decode("utf-8-sig").splitlines()
    if not lines or "source_id" not in lines[0].lower() or len(lines) >= 30001:
        raise Unavailable("missing or truncated Gaia catalog")
    lines[0] = lines[0].lower()
    rows = list(csv.DictReader(lines))
    if len(rows) < 10:
        raise Unavailable("insufficient Gaia sources")

    def col(k):
        return np.array([float(row[k] or "nan") for row in rows])

    ids = np.array([r["source_id"] for r in rows])
    ra, dec = col("ra"), col("dec")
    pix = fits_xy(w, h, ra, dec)
    sep = cKDTree(pix).query(pix, k=2)[0][:, 1] * 2.75
    pm = np.stack([col("pmra"), col("pmdec")], axis=1)
    speed = np.linalg.norm(pm, axis=1)
    parallax = col("parallax")
    mag = col("phot_g_mean_mag")
    # No WISE offsets or proper-motion residuals in the selection rule.
    clean = (
        (sep > 12)
        & (mag > 9.8)
        & (mag < 17.8)
        & (col("ruwe") < 1.3)
        & (col("pmra_error") < 1.4)
        & (col("pmdec_error") < 1.4)
    )
    clean &= (
        np.all((pix > 12) & (pix < [width - 13, h - 13]), axis=1)
        & np.isfinite(speed)
        & np.isfinite(parallax)
    )
    idx = np.flatnonzero((speed < 30) & (abs(parallax) < 6) & clean)
    # Bound CPU on rich fields without selecting by WISE residuals.
    if len(idx) > 240:
        idx = np.random.default_rng(14).choice(idx, 240, replace=False)
    if len(idx) < 10:
        raise Unavailable("too few isolated Gaia references")
    times = np.stack(
        [astrometric_epochs(t, dates, ra[idx], dec[idx]) for t in tables], axis=2
    )
    for n, j in enumerate(idx):
        dt = times[n, :, :, 0]
        apparent = dt[..., None] * pm[j] + parallax[j] * times[n, :, :, 1:]
        predicted = fits_xy(
            w,
            h,
            ra[j] + apparent[..., 0] / (3.6e6 * np.cos(np.radians(dec[j]))),
            dec[j] + apparent[..., 1] / 3.6e6,
        )
        yield dict(id=ids[j], ra=ra[j], dec=dec[j], xy=pix[j], gaia=predicted)


def cut(image, xy, size=19):
    origin = np.rint(xy).astype(int) - size // 2
    x, y = origin
    return image[..., y : y + size, x : x + size], origin


def centroid(img, expected):
    y, x = np.indices(img.shape)
    d = (x - expected[0]) ** 2 + (y - expected[1]) ** 2
    keep = (d < 4.5**2) & np.isfinite(img)
    if keep.sum() < 50:
        raise ValueError("gap")
    sky = np.nanmedian(img[d > 5.5**2])
    rms = 1.4826 * np.nanmedian(np.abs(img[d > 5.5**2] - sky))
    peak = np.nanmax(img[d < 1.9**2]) - sky
    if not (rms > 0 and peak > 3 * rms):
        raise ValueError("weak")
    x = x[keep]
    y = y[keep]
    z = (img[keep] - sky) / peak

    def pred(p):
        a, b, h, r, s, t = p
        return h * np.exp(-0.5 * (((x - a) / r) ** 2 + ((y - b) / s) ** 2))

    def fun(p):
        return pred(p) + p[5] - z

    def jac(p):
        a, b, h, r, s, t = p
        v = pred(p)
        dx = (x - a) / r
        dy = (y - b) / s
        return np.column_stack(
            [
                v * dx / r,
                v * dy / s,
                v / h,
                v * dx**2 / r,
                v * dy**2 / s,
                np.ones_like(v),
            ]
        )

    fit = least_squares(
        fun, [*expected, 1.0, 1.0, 1.0, 0.0], jac=jac, method="lm", max_nfev=40
    )
    if not fit.success:
        raise ValueError("centroid did not converge")
    p = fit.x
    shape = np.sqrt(np.mean(fit.fun**2)) / max(p[2], 0.1)
    return p[:2], np.array([peak * p[2] / rms, *p[3:5], shape, peak * p[2]])


def measure(img, origin, entry):
    pos = []
    qual = []
    for epoch in range(2):
        pe = []
        qe = []
        for b in range(2):
            p, q = centroid(img[epoch, b], entry["xy"] - origin)
            pe.append(p + origin)
            qe.append(q)
        pos.append(pe)
        qual.append(qe)
    return np.array(pos), np.array(qual)


def goodfit(q):
    return bool(
        np.all(q[..., 0] > 18)
        and np.all(q[..., 1:3] > 0.70)
        and np.all(q[..., 1:3] < 1.34)
        and np.all(q[..., 3] < 0.075)
        and np.max(q[..., 4]) < 55000
    )


def separate(ra, dec, a, d):
    # Great-circle separation in degrees, including close to a pole and across RA=0.
    v = np.sin(np.radians((np.asarray(d) - dec) / 2)) ** 2
    v += (
        np.cos(np.radians(dec))
        * np.cos(np.radians(d))
        * np.sin(np.radians((np.asarray(a) - ra) / 2)) ** 2
    )
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(v, 0, 1))))


def fit_field(tile, ra, dec, groups, sample_tile, folder, client):
    flux, dates = sample_tile(groups, None)
    w = native_wcs(groups[0][1, "img"].header)
    stars = []
    rows = client.gaia(ra, dec)
    tables = [exposure_table(folder, tile, b, client) for b in (1, 2)]
    for e in catalog(rows, w, *flux.shape[-2:], dates, tables):
        img, origin = cut(flux, e["xy"])
        if not np.isfinite(img).all():
            continue
        try:
            pos, q = measure(img, origin, e)
        except (ValueError, FloatingPointError):
            continue
        err = pos - e["gaia"]
        if goodfit(q) and np.isfinite(err).all():
            stars.append([e["ra"], e["dec"], err.tolist()])
    return dict(version=VERSION, tile=tile, center=[ra, dec], mjds=dates, stars=stars)


def estimate(field, ra, dec):
    stars = field["stars"]
    if len(stars) < 10:
        raise Unavailable("fewer than ten clean references")
    a, d, errors = zip(*stars)
    dist = separate(ra, dec, a, d)
    r = np.asarray(errors)[dist > 30.0 / 3600]
    n = len(r)
    if n < 10:
        raise Unavailable("fewer than ten references outside target exclusion")
    shift = np.median(r, axis=0)
    delta = r[:, 1] - r[:, 0]
    scatter = np.median(abs(delta - np.median(delta, axis=0)), axis=0) * 1.4826
    unc = np.linalg.norm(scatter, axis=1) * 1.2533 * MAS / np.sqrt(n)
    if not (np.max(unc) < 70 and np.max(abs(shift)) < 0.35):
        raise Unavailable("uncertain or excessive Gaia translation")
    # Cross-check the displacement on stars excluded from each individual fit.
    # Reject solutions that worsen median residuals beyond the estimated noise.
    held = np.array([np.median(np.delete(r, i, axis=0), axis=0) for i in range(n)])

    def median_mas(x):
        return np.median(np.linalg.norm(x, axis=-1), axis=0) * MAS

    before = median_mas(delta)
    after = median_mas(delta - (held[:, 1] - held[:, 0]))
    if np.any(after > before + unc):
        raise Unavailable("failed held-out motion check")
    return dict(
        version=VERSION,
        catalog="Gaia DR3",
        tile=field["tile"],
        mjds=field["mjds"],
        field_center=field["center"],
        reference_count=n,
        exclusion_arcsec=30,
        applied_shift_xy_pixels=(-shift).tolist(),
        displacement_uncertainty_mas=unc.tolist(),
        held_out_before_mas=before.tolist(),
        held_out_after_mas=after.tolist(),
    )


def valid(reg, tile, dates=None):
    try:
        if (
            not isinstance(reg, dict)
            or reg.get("version") != VERSION
            or reg.get("tile") != tile
        ):
            return False
        shifts = np.asarray(reg["applied_shift_xy_pixels"], float)
        errors = np.asarray(reg["displacement_uncertainty_mas"], float)
        return bool(
            re.fullmatch(r"[0-9]{4}[mp][0-9]{3}", tile)
            and shifts.shape == (2, 2, 2)
            and np.max(abs(shifts)) < 0.35
            and errors.shape == (2,)
            and np.all((errors >= 0) & (errors < 70))
            and reg["reference_count"] >= 10
            and (dates is None or np.allclose(reg["mjds"], dates, atol=1e-5, rtol=0))
        )
    except (ValueError, KeyError, TypeError):
        return False


def cached(roots, tile, ra, dec, dates):
    """Nearest compatible patch only. Recompute the exclusion and uncertainty."""
    if not isinstance(tile, str) or not re.fullmatch(r"[0-9]{4}[mp][0-9]{3}", tile):
        return None
    nearby = []
    for root in roots:
        for p in (root / tile).glob("*.json"):
            try:
                a, d = map(float, p.stem.split("_"))
                dist = separate(ra, dec, a, d)
                if dist <= MAX_DISTANCE:
                    nearby.append((dist, p))
            except ValueError:
                continue
    for _, p in sorted(nearby):
        try:
            field = json.loads(p.read_bytes())
            if (
                field["version"] != VERSION
                or field["tile"] != tile
                or separate(ra, dec, *field["center"]) > MAX_DISTANCE
                or not np.allclose(field["mjds"], dates, atol=1e-5, rtol=0)
            ):
                continue
            reg = estimate(field, ra, dec)
            if valid(reg, tile, dates):
                return reg
        except (KeyError, TypeError, ValueError, OSError, IndexError):
            continue
    return None


def solution(
    root,
    tile,
    ra,
    dec,
    dates,
    load_release,
    sample_tile,
    *,
    client=None,
    wide=None,
    offline=False,
):
    if not re.fullmatch(r"[0-9]{4}[mp][0-9]{3}", tile):
        raise Unavailable("bad tile")
    with _locks[hash(tile) % len(_locks)]:
        reg = cached(dict.fromkeys((root, VETTING)), tile, ra, dec, dates)
        if reg:
            return reg
        if offline:
            raise Unavailable("no local Gaia calibration")
        client = client or Client()
        folder = root / tile
        if wide is None:
            wide = []
            with TemporaryDirectory() as tmp:
                for release in ("neo1", "neo5", "neo11"):
                    p = Path(tmp) / "wide.tgz"
                    p.write_bytes(client.cutout(ra, dec, release, 321))
                    wide.append(load_release(p)[tile])
        field = fit_field(tile, ra, dec, wide, sample_tile, folder, client)
        reg = estimate(field, ra, dec)
        if not valid(reg, tile, dates):
            raise Unavailable("different calibration epochs")
        save(
            folder / f"{ra:.9f}_{dec:.9f}.json",
            json.dumps(field, allow_nan=False).encode(),
        )
        return reg


def resample(flux, x, y, registration):
    # Positive applied motion is right/down. Inverse map from fixed output to input.
    shift = np.asarray(registration["applied_shift_xy_pixels"])
    result = np.empty((2, 2, *x.shape))
    if not np.isfinite(flux).all():
        raise Unavailable("gap in registration input")
    for i, b in np.ndindex(2, 2):
        dx, dy = shift[i, b]
        result[i, b] = map_coordinates(
            flux[i, b], [y - dy, x - dx], order=5, mode="constant", cval=np.nan
        )
    if not np.isfinite(result).all():
        raise Unavailable("missing padding")
    return result


def project(groups, sample_tile, registration, *, sky=None, wcs=None):
    """Sample once onto the original Vetting grid or a fixed ICRS finder grid."""
    flux, dates = sample_tile(groups, None)
    h = groups[0][1, "img"].header
    if not valid(registration, registration.get("tile"), dates):
        raise Unavailable("registration mismatch")
    if wcs is not None:
        if (
            wcs["NAXIS1"] != 19
            or wcs["NAXIS2"] != 19
            or any(h[k] != wcs[k] for k in ("CRVAL1", "CRVAL2"))
        ):
            raise Unavailable("different native tile")
        x0 = h["CRPIX1"] - wcs["CRPIX1"]
        y0 = h["NAXIS2"] - 19 - (h["CRPIX2"] - wcs["CRPIX2"])
        if not (float(x0).is_integer() and float(y0).is_integer()):
            raise Unavailable("nonintegral native crop")
        y, x = np.indices((19, 19), dtype=float)
        x += x0
        y += y0
    else:
        x, up = native_wcs(h).world_to_pixel(sky)
        y = flux.shape[-2] - 1 - up
    # Use exactly the same support for a large calibration cutout and a small stamp.
    left, top = int(np.floor(x.min())) - 5, int(np.floor(y.min())) - 5
    right, bottom = int(np.ceil(x.max())) + 6, int(np.ceil(y.max())) + 6
    if min(left, top) < 0 or right > flux.shape[-1] or bottom > flux.shape[-2]:
        raise Unavailable("missing five-pixel margin")
    return (
        resample(flux[..., top:bottom, left:right], x - left, y - top, registration),
        dates,
    )
