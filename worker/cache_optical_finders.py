"""Build local, co-registered 50-arcsec optical finders for explicit queue targets."""

import argparse
import display_scale

from concurrent.futures import ThreadPoolExecutor

import csv

from io import BytesIO

from itertools import product

import json

from pathlib import Path

import sys

import threading

import time

from urllib.error import HTTPError

from xml.etree import ElementTree

from astropy.io import fits

from astropy.wcs import WCS

import numpy as np

from PIL import Image

from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter

from scipy.spatial import cKDTree

from mocaviz.local_optical import CACHE, PROFILE, TARGET_ID, VETTING_DISPLAY, manifest, position_offset, target_folder

ACQUISITION = Path.home() / "Documents/Python/Python_Packages/sublime/wiseview_web"

PS = "https://ps1images.stsci.edu/cgi-bin/"

DES = "https://cutout.linea.org.br/api/sync"

DISPLAY_VERSION = "sky-color-v2"

SIDE = 200

FOV = 50.0

SCALE = FOV / SIDE

CENTER = (SIDE - 1) / 2

Y, X = np.indices((SIDE, SIDE), dtype=float)

GRID = np.array([X, Y]) - CENTER

class NoCoverage(Exception):
    pass

def configure(width):
    global FOV,SCALE
    FOV=float(width)
    SCALE=FOV/SIDE

def cutout_side():
    return max(128,int(np.ceil(FOV*1.5/.25)))

def grid(ra, dec):
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [CENTER + 1] * 2
    wcs.wcs.crval = [ra, dec]
    wcs.wcs.cdelt = [-SCALE / 3600, SCALE / 3600]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.radesys = "ICRS"
    return wcs.pixel_to_world(X, SIDE - 1 - Y)

def image_fits(raw, sky, survey):
    with fits.open(BytesIO(raw), memmap=False) as hdus:
        hdu = next(h for h in hdus if h.data is not None and h.data.ndim == 2)
        header = hdu.header
        native = hdu.data.astype(np.float32)
        px, py = WCS(header, naxis=2).world_to_pixel(sky)
        flux = map_coordinates(native, [py, px], order=1, mode="constant", cval=np.nan)
        if survey == "des":
            zp = header.get("MAGZERO", header.get("MAGZP"))
            if zp is None:
                raise ValueError("DES flux zeropoint missing")
        elif survey == "ps1":
            # PS1 stacks use the summed exposure time, not a count rate.
            # https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812339/
            zp, exposure = header.get("FPA.ZP"), header.get("EXPTIME")
            if zp is None or not exposure or not np.isfinite(exposure) or exposure <= 0:
                raise ValueError("Pan-STARRS stack calibration missing")
            zp = float(zp) + 2.5 * np.log10(exposure)
        else:
            zp = header.get("MAGZERO", header.get("MAGZP", header.get("MAGZPT")))
        return clean_plane(flux, zp)

def clean_plane(flux, zp=None):
    center = flux[SIDE//2-5:SIDE//2+5, SIDE//2-5:SIDE//2+5]
    if np.isfinite(flux).mean() < .84 or np.isfinite(center).mean() < .9:
        raise NoCoverage("insufficient cutout coverage")
    bg = np.nanmedian(flux)
    noise = 1.4826 * np.nanmedian(np.abs(flux - bg))
    if not np.isfinite(noise) or noise <= 0:
        raise NoCoverage("empty band")
    response = 10 ** (.4 * (25 - float(zp))) if zp is not None else 1 / noise
    return (flux - bg) * response, zp is not None

def stars(image, threshold=5):
    """Subpixel centroids of isolated local maxima in a background-subtracted plane."""
    usable = np.nan_to_num(image)
    ps = gaussian_filter(usable, 1) - gaussian_filter(usable, 8)
    noise = 1.4826 * np.median(abs(ps - np.median(ps)))
    yy, xx = np.where((ps == maximum_filter(ps, size=9)) & (ps > max(threshold * noise, 1e-6)))
    keep = (xx > 7) & (yy > 7) & (xx < SIDE-8) & (yy < SIDE-8)
    xx, yy = xx[keep], yy[keep]
    coords = []
    for j in np.argsort(ps[yy, xx])[-60:][::-1]:
        x, y = xx[j], yy[j]
        weights = np.maximum(ps[y-2:y+3, x-2:x+3], 0)
        if np.sum(weights) > 0:
            coords.append([np.sum(weights * GRID[0, y-2:y+3, x-2:x+3]) / weights.sum(),
                           np.sum(weights * GRID[1, y-2:y+3, x-2:x+3]) / weights.sum()])
    return np.asarray(coords).reshape(-1, 2)

def register(reference, moving, max_shift=12, allow_scale=False):
    """Fit small scale and pointing corrections with reciprocal and robust matches."""
    if min(len(reference), len(moving)) < 3:
        return None
    # Do not use the science target as a registration anchor. A real motion
    # between epochs should remain visible in the aligned images.
    a = reference[np.linalg.norm(reference, axis=1) >= 12]
    b = moving[np.linalg.norm(moving, axis=1) >= 12]
    if min(len(a), len(b)) < 3:
        return None
    best = None
    tree = cKDTree(a)
    for scale in ([.88, .94, 1, 1.06, 1.12] if allow_scale else [1]):
        pred = b * scale
        candidates = (a[:35, None, :] - pred[None, :35, :]).reshape(-1, 2)
        candidates = candidates[np.linalg.norm(candidates, axis=1) <= max_shift]
        if len(candidates) == 0:
            continue
        dist, i = tree.query((pred[None, :, :] + candidates[:, None, :]).reshape(-1, 2))
        dist = dist.reshape(len(candidates), len(b))
        i = i.reshape(dist.shape)
        for j in np.argsort(np.sum(dist < 3, axis=1))[-8:]:
            guess = candidates[j]
            good = dist[j] < 3
            if good.sum() < 3:
                continue
            # Reciprocal matches prevent a split image centroid from being
            # counted as multiple independent stars.
            src = np.flatnonzero(good)
            dst = i[j, good]
            unique = cKDTree(pred + guess).query(a[dst])[1] == src
            src, dst = src[unique], dst[unique]
            if len(src) < 3 or np.ptp(a[dst], axis=0).max() < 24:
                continue
            x, y = b[src], a[dst]
            if allow_scale:
                dx, dy = x - x.mean(axis=0), y - y.mean(axis=0)
                fit_scale = np.clip(np.sum(dx*dy) / np.sum(dx*dx), .85, 1.15)
            else:
                fit_scale = 1.
            shift = np.median(y - fit_scale * x, axis=0)
            residual = np.linalg.norm(y - fit_scale * x - shift, axis=1)
            keep = residual <= 2.8
            if keep.sum() < 3:
                continue
            rms = np.sqrt(np.mean(residual[keep] ** 2))
            score = keep.sum() - .5*rms - .025*np.linalg.norm(shift) - abs(fit_scale-1)
            if best is None or score > best[0]:
                best = score, fit_scale, shift, x[keep], y[keep], rms
    return best[1:] if best is not None else None

def warp(image, scale=1., shift=(0., 0.)):
    coords = (GRID - np.asarray(shift)[:, None, None]) / scale + CENTER
    return map_coordinates(image, coords[::-1], order=1, mode="constant", cval=np.nan)

def aperture(image, coords):
    yy, xx = np.indices((13, 13)) - 6
    r2 = xx**2 + yy**2
    values = []
    for x, y in np.rint(coords + CENTER).astype(int):
        if not (6 <= x < SIDE-6 and 6 <= y < SIDE-6):
            values.append(np.nan)
            continue
        stamp = image[y-6:y+7, x-6:x+7]
        values.append(np.nansum(stamp[r2 <= 16] - np.nanmedian(stamp[r2 >= 25])))
    return np.asarray(values)

def display_gain(image, reference, coords):
    if len(coords) < 3:
        return None
    source, target = aperture(image, coords), aperture(reference, coords)

    # Marginal measurements can strongly bias the gain of a shallow band.
    def reliable(plane, flux):
        core = smooth_valid(plane, 1.5)
        sky, rms = sky_noise(core)
        x, y = np.rint(coords + CENTER).astype(int).T
        return (flux > 0) & (core[y, x] - sky > 4 * rms)

    use = reliable(image, source) & reliable(reference, target)
    if use.sum() < 3:
        return None
    ratios = np.log(target[use] / source[use])
    median = np.median(ratios)
    good = abs(ratios - median) < .40
    if good.sum() < 3:
        return None
    return float(np.exp(np.median(ratios[good])))

def common_seeing(planes, coords):
    """Match the displayed band PSFs to suppress color fringes on field stars."""
    yy, xx = np.indices((15, 15)) - 7
    r2 = xx**2 + yy**2
    widths = []
    for plane in planes:
        estimates = []
        for x, y in np.rint(coords + CENTER).astype(int):
            if not (7 <= x < SIDE-7 and 7 <= y < SIDE-7):
                continue
            stamp = plane[y-7:y+8, x-7:x+8]
            weights = np.maximum(stamp - np.nanmedian(stamp[r2 >= 36]), 0)
            weights[r2 >= 36] = 0
            total = np.nansum(weights)
            if total <= 0:
                continue
            dx, dy = np.nansum(xx*weights)/total, np.nansum(yy*weights)/total
            if max(abs(dx), abs(dy)) <= 2:
                m2 = np.nansum(((xx-dx)**2 + (yy-dy)**2)*weights)/total
                estimates.append(np.sqrt(m2/2))
        widths.append(float(np.median(estimates)) if len(estimates) >= 3 else None)
    if any(width is None for width in widths):
        return planes
    common = max(widths)
    return [smooth_valid(plane, np.sqrt(max(0, common**2-width**2)))
            for plane, width in zip(planes, widths)]

def sky_noise(values):
    """Robust center and RMS per band on the *displayed* spatial scale."""
    sky = np.nanmedian(values, axis=(0, 1))
    noise = 1.4826 * np.nanmedian(np.abs(values - sky), axis=(0, 1))
    return sky, np.maximum(noise, 1e-12)

def smooth_valid(image, sigma):
    """Convolve only measured pixels and retain the original footprint."""
    valid = np.isfinite(image)
    if valid.all():
        return gaussian_filter(image, sigma)
    weight = gaussian_filter(valid.astype(float), sigma)
    smooth = gaussian_filter(np.where(valid, image, 0.), sigma)
    return np.divide(smooth, weight, out=np.full_like(smooth, np.nan), where=valid & (weight > 0))

DISPLAY_GAIN = {"y": .82, "z": .96, "i": 1.28, "r": 1.43, "g": 1.58}

def ratio_display(lum, smooth, rms):
    """Experimental RGB view with the same luminance, white point and sky as the pilot."""
    # Estimate each color from the measured band and a neutral prior. A weak
    # channel is informative when it could have detected the brightest band.
    valid = np.isfinite(smooth)
    light = np.nan_to_num(np.maximum(smooth, 0))
    signal = np.maximum(0, np.max(light - 2 * rms, axis=-1, keepdims=True))
    confidence = valid * (signal**2 / (signal**2 + (3.5 * rms)**2))
    pivot = np.sum(light * confidence, axis=-1, keepdims=True) / np.maximum(
        confidence.sum(axis=-1, keepdims=True), 1e-16)
    estimate = pivot + (light - pivot) * confidence
    peak = estimate.max(axis=-1, keepdims=True)
    relative = np.divide(estimate, peak, out=np.ones_like(estimate), where=peak > 0)**.85
    contrast = .94 * np.clip((lum - 44) / 80, 0, 1)**1.2
    # Give a one-band source enough headroom to remain visible on gray sky.
    strength = 1 - relative.mean(axis=-1, keepdims=True)
    lift = np.clip((lum - 44) / 88, 0, 1) * strength * .52
    value = lum + lift * (255 - lum)
    rgb = value + contrast * np.maximum(0, value - 34) * (relative - 1)
    return Image.fromarray(np.uint8(np.clip(np.nan_to_num(rgb), 0, 255) + .5))

def stretch(planes, labels, *, band_ratios=False):
    """Separate signed sky detail from color, as in Coordinate Review.

    The luminance scale is in local noise units. Band ratios still use the
    calibrated fluxes with the same display white point in all surveys.
    """
    detail = np.stack([smooth_valid(p, .60) for p in planes], axis=-1)
    sky, noise = display_scale.display_stats(detail,FOV)
    detail -= sky
    # Less aggressive than inverse variance so a red-only source still
    # contributes in a shallow Y exposure. Measure the combined noise directly
    # because reprojection and PSF matching correlate neighboring pixels.
    weight = np.isfinite(detail) / noise**1.15
    # Standardize the noise for the actual subset of bands at each pixel.
    # At a footprint edge the only remaining plane may be a very shallow Y.
    expected = np.sqrt(np.sum((weight * noise)**2, axis=-1, keepdims=True))
    light = np.nansum(weight * detail, axis=-1, keepdims=True) / np.maximum(expected, 1e-30)
    light[expected == 0] = np.nan
    center, sigma = display_scale.display_stats(light,FOV)
    sn = (light - center) / sigma
    lum = 44 + 62 * np.arcsinh(sn / 5.9)
    lum = np.where(lum > 180, 180 + 61 * np.tanh((lum - 180) / 61), lum)
    rgb = np.repeat(lum, 3, axis=-1)

    if len(planes) > 1:
        # Estimate color over a stellar core, leaving the sharper luminance
        # image alone. A noisy Y measurement should not turn a z/i source
        # green or purple. Weight each measured color by its own confidence.
        smooth = np.stack([smooth_valid(detail[..., j], 1.9) * DISPLAY_GAIN[band]
                           for j, band in enumerate(labels)], axis=-1)
        sky, rms = display_scale.display_stats(smooth,FOV)
        smooth -= sky
        if band_ratios and len(labels) == 3:
            return ratio_display(lum, smooth, rms)
        a, b = ([0, 0, 1], [2, 1, 2]) if len(labels) == 3 else ([0], [1])
        error = np.hypot(rms[a], rms[b])
        mean = (np.maximum(smooth[..., a], 0) + np.maximum(smooth[..., b], 0)) / 2
        scale = np.hypot(mean, 4.5 * error)
        reliability = np.nan_to_num((mean / scale)**2)
        delta = np.nan_to_num((smooth[..., a] - smooth[..., b]) / scale)
        if len(labels) == 3:
            # Long-short color plus the two adjacent colors. Retain curvature
            # of the spectrum only where both adjacent colors are measured.
            slope = (delta * reliability * [1, .72, .72]).sum(axis=-1, keepdims=True)
            curve = (delta[..., 2:] - delta[..., 1:2]) * np.minimum(
                reliability[..., 2:], reliability[..., 1:2])
        else:
            slope, curve = delta * reliability, 0
        slope /= reliability.sum(axis=-1, keepdims=True) + .55
        hue = np.tanh(2.1 * slope) * np.array([1., .04, -1.1])
        hue += np.tanh(curve) * np.array([-.16, .32, -.16])
        rgb += 78 * np.clip((lum - 44) / 103, 0, 1)**1.3 * hue

    # Roll off highlights without clipping the brightest channel independently.
    rgb *= 255 / np.maximum(rgb.max(axis=-1, keepdims=True), 255)
    return Image.fromarray(np.uint8(np.clip(np.nan_to_num(rgb), 0, 255) + .5))

def fetch_inputs(archives, target, raw_dir, sky, downloader, *, all_bands=False):
    key, ra, dec = target
    print(f"{time.strftime('%H:%M:%S')} {key} reading optical cutouts", flush=True)

    def cached_fits(survey, band, download):
        path = raw_dir / f"{key}-{survey}-{band}.fits" if raw_dir else None
        if path and path.is_file():
            return image_fits(path.read_bytes(), sky, survey)
        if downloader is None:
            raise FileNotFoundError()
        raw = download()
        data = image_fits(raw, sky, survey)
        if path:
            archives.cache.put(path, raw)
        return data

    catalogs = {}
    errors = {}
    for survey in ("ps1", "des"):
        if survey == "ps1" and dec < -31.5:
            continue
        bands = {}
        listing = None
        for band in "yzirg":
            if not all_bands and band in "rg" and len(bands) >= 3:
                break
            try:
                def retrieve():
                    nonlocal listing
                    if survey == "ps1":
                        if listing is None:
                            listing = archives.ps1(downloader, ra, dec)
                        if band not in listing:
                            raise NoCoverage()
                        url = archives.url(PS+"fitscut.cgi", ra=ra, dec=dec, size=cutout_side(),
                                           format="fits", red=listing[band])
                    else:
                        url = archives.url(DES, ID="des_dr2", POS=f"CIRCLE {ra} {dec} {.75*FOV/3600}",
                                           BAND=band.upper() if band == "y" else band, format="fits", color="false")
                    return downloader.get(url, limit=16_000_000, timeout=25, missing=True)
                bands[band] = cached_fits(survey, band, retrieve)
            except (FileNotFoundError, NoCoverage, archives.NoCoverage):
                continue
            except HTTPError as e:
                if survey == "des" and e.code == 422 and b"No files found for band" in e.read(4096):
                    continue
                errors[survey] = type(e).__name__
            except (OSError, ValueError, StopIteration) as e:
                errors[survey] = str(e)
        if bands:
            catalogs[survey] = bands
    return catalogs, errors

def cached_nsc(archives, target):
    """Use the existing NSC DR2 archive previews, and register each band separately."""
    key, ra, dec = target
    if not key.isdigit():
        return {}, ""
    oid = int(key)
    folder = archives.cache.folder(oid)
    try:
        doc = json.loads((folder / f"{oid}-nsc.json").read_text())
        dx, dy = position_offset(ra, dec, doc["ra"], doc["dec"])
    except (OSError, ValueError, KeyError, TypeError):
        return {}, ""
    if max(abs(dx), abs(dy)) > 4:
        return {}, ""
    for slug in ("nsc-izy", "nsc-dr2"):
        result = doc["results"].get(slug, {})
        if result.get("status") != "ready":
            continue
        title = result["title"]
        try:
            with Image.open(folder / f"{oid}-{slug}.png") as png:
                pixels = np.asarray(png.convert("RGB"), dtype=float)
        except OSError:
            continue
        if slug == "nsc-dr2" and abs(pixels.shape[0] - pixels.shape[1]) > 3:
            continue
        h, w = pixels.shape[:2]
        # The source downloader's NSC SIA query uses a 75″ window. This
        # applies to its local NSC previews even though the group index says 50″.
        xy = [GRID[1] * SCALE * h / 75 + dy*h/75 + (h-1)/2,
              GRID[0] * SCALE * w / 75 + dx*w/75 + (w-1)/2]
        names = "izy" if slug == "nsc-izy" else title.split()[2].lower()
        if len(names) not in (1, 3) or any(b not in "yzirg" for b in names):
            continue
        bands = {}
        for i, band in enumerate(names):
            try:
                image = map_coordinates(pixels[:,:,i], xy, order=1, mode="constant", cval=np.nan)
                bands[band] = clean_plane(image)
            except NoCoverage:
                pass
        if bands:
            return bands, title
    return {}, ""

def nsc_exposures(archives, downloader, ra, dec):
    """Find compact NSC science cutouts when the SIA image index is offline."""
    def query(sql):
        url = archives.url("https://datalab.noirlab.edu/tap/sync", QUERY=sql,
                           FORMAT="csv", REQUEST="doQuery", LANG="ADQL")
        table = csv.DictReader(downloader.get(url, limit=archives.TABLE_LIMIT,
                                              timeout=35).decode().splitlines())
        if not table.fieldnames or table.fieldnames[0] not in {"id", "exposure"}:
            raise ValueError("NSC exposure index unavailable")
        return list(table)

    # Bound the sky region explicitly to keep these small lookups indexable.
    width = min(.45, .014 / max(.01, np.cos(np.deg2rad(dec))))
    lo, hi = ra - width, ra + width
    ra_clause = (f"ra BETWEEN {lo} AND {hi}" if lo >= 0 and hi < 360
                 else f"(ra >= {lo % 360} OR ra <= {hi % 360})")
    objects = query(f"SELECT TOP 12 id FROM nsc_dr2.object WHERE {ra_clause} "
                    f"AND dec BETWEEN {dec-.014} AND {dec+.014} AND imag < 22 ORDER BY imag")
    if not objects:
        return []
    ids = ",".join("'" + r["id"].replace("'", "''") + "'" for r in objects)
    rows = query("SELECT TOP 500 exposure,ccdnum,filter,x,y,fwhm,magerr_auto,mjd "
                 f"FROM nsc_dr2.meas WHERE objectid IN ({ids})")
    grouped, dates = {}, {}
    for row in rows:
        try:
            key = row["filter"].lower(), row["exposure"], int(row["ccdnum"])
            stats = [float(row[k]) for k in ("x", "y", "fwhm", "magerr_auto")]
            if np.isfinite(stats).all() and min(stats[2:]) > 0:
                grouped.setdefault(key, []).append(stats)
                dates[key] = row.get("mjd")
        except (ValueError, KeyError, TypeError):
            continue
    results = []
    for (band, exposure, ccd), samples in grouped.items():
        x, y, seeing, error = np.median(samples, axis=0)
        edge = min(x, 2046-x, y, 4094-y)
        # Prefer deep exposures with multiple stellar detections away from
        # the CCD edge, rather than the smallest reported FWHM of one object.
        rank = (edge < 180, max(error, .008)**.8 * seeing**.42 / len(samples))
        results.append(dict(obs_bandpass=band, prodtype="image", exposure=exposure,
                            ccd=ccd, rank=rank, mjd=dates[band, exposure, ccd]))
    return sorted(results, key=lambda row: row["rank"])

def prefer_nearby_epochs(rows):
    """Favor near-simultaneous NSC exposures among the best candidates.

    A field-star transform cannot remove a moving target's color fringes.
    Preserve the same four tries per filter and the original quality order
    when the archive lacks dates or offers no comparable alternatives.
    """
    choices = []
    for band in "yzirg":
        candidates = [r for r in rows if r.get("obs_bandpass", "").lower() == band
                      and r.get("prodtype", "").lower() == "image"][:4]
        if not candidates:
            continue
        options = []
        for row in candidates:
            try:
                mjd = float(row.get("mjd") or row.get("t_min") or row.get("mjd_obs"))
                edge, score = row["rank"] if "rank" in row else (False, float(row["seeing"]))
                if not (np.isfinite(mjd) and mjd > 0 and np.isfinite(score) and score > 0):
                    raise ValueError
            except (KeyError, ValueError, TypeError):
                if not options:
                    break
                continue
            if not options:
                best_edge, best_score = edge, score
            if edge == best_edge and score <= 1.25 * best_score:
                options.append((mjd, score / best_score, row))
        if options:
            choices.append(options)
        if len(choices) == 3:
            break
    if len(choices) < 2:
        return rows

    def cost(group):
        dates = [item[0] for item in group]
        # Within a month favor quality. The total score breaks ties between
        # groups with comparable time spans.
        return max(30., max(dates) - min(dates)), sum(item[1] for item in group)

    selected = min(product(*choices), key=cost)
    preferred = {id(item[2]) for item in selected}
    return sorted(rows, key=lambda row: id(row) not in preferred)

def nsc_cutout(archives, downloader, row, ra, dec):
    if "rank" not in row:
        url = row.get("acref") or row.get("access_url")
        if not url:
            raise NoCoverage("missing NSC image URL")
        url = archives.preview_url(url.replace("&amp;", "&"))
        return downloader.get(url, limit=16_000_000, timeout=25, missing=True)

    extension = row["ccd"]
    for _ in range(2):
        # The service needs literal commas in POS/SIZE. Escaping them can
        # return the entire detector instead of a small FITS cutout.
        url = archives.url("https://datalab.noirlab.edu/svc/cutout", col="nsc_dr2",
                           siaRef=row["exposure"] + ".fits.fz", extn=extension)
        raw = downloader.get(f"{url}&POS={ra},{dec}&SIZE={max(.023,1.6*FOV/3600)},{max(.023,1.6*FOV/3600)}",
                             limit=16_000_000, timeout=30, missing=True)
        with fits.open(BytesIO(raw), memmap=False) as hdus:
            h = next(hdu.header for hdu in hdus if hdu.header.get("NAXIS") == 2)
            offset = row["ccd"] - int(h.get("CCDNUM", row["ccd"]))
            if not offset:
                if str(h.get("FILTER", "")).lower()[:1] != row["obs_bandpass"]:
                    raise NoCoverage("unexpected NSC filter")
                return raw
            extension += offset
    raise NoCoverage("unexpected NSC detector")

def sharp_outliers(plane):
    """Prefer another exposure over masking very sharp, high-S/N features."""
    small, broad = (smooth_valid(plane, s) for s in (.45, 1.5))
    sky, noise = sky_noise(small)
    peak = small - sky
    baseline = np.maximum(broad - np.nanmedian(broad), 0) + 3 * noise
    return int(np.sum((peak > 12 * noise) & (peak > 2.1 * baseline)))

def fetch_nsc(archives, target, sky, downloader, raw_dir, *, all_bands=False):
    """Start with science FITS and its own WCS for each available NSC filter."""
    key, ra, dec = target
    bands = {}
    errors = {}
    for band in "yzirg":
        path = raw_dir / f"{key}-nsc-{band}.fits" if raw_dir else None
        if path and path.is_file():
            try:
                bands[band] = image_fits(path.read_bytes(), sky, "nsc")
            except (OSError, ValueError, NoCoverage, StopIteration) as e:
                errors["nsc"] = str(e)
    required = set("yzirg" if all_bands else "yzi")
    if required <= bands.keys() or downloader is None:
        return bands, errors if required <= bands.keys() else {"nsc": "no fresh NSC FITS"}
    addr = archives.recipe._sia_query_url(archives.NSC_MONO, ra_deg=ra, dec_deg=dec, fov_arcsec=max(75,FOV*1.5))
    try:
        if time.monotonic() < getattr(downloader, "nsc_sia_retry_after", 0):
            raise ValueError("NSC SIA temporarily unavailable")
        xml = ElementTree.fromstring(downloader.get(addr, limit=archives.TABLE_LIMIT))
        if any(item.get("value") in {"ERROR", "OVERFLOW"} for item in xml.findall(".//{*}INFO")):
            raise ValueError("NSC SIA unavailable")
        names = [v.get("name", "").lower() for v in xml.findall(".//{*}FIELD")]
        rows = [dict(zip(names, (cell.text or "" for cell in row))) for row in xml.findall(".//{*}TR")]
        rows.sort(key=lambda r: float(r.get("seeing") or 99))
    except (ValueError, OSError, ElementTree.ParseError):
        if time.monotonic() >= getattr(downloader, "nsc_sia_retry_after", 0):
            downloader.nsc_sia_retry_after = time.monotonic() + 900
        try:
            rows = nsc_exposures(archives, downloader, ra, dec)
        except (OSError, ValueError, KeyError, csv.Error) as exc:
            return bands, {"nsc": str(exc)}
    rows = prefer_nearby_epochs(rows)
    for band in "yzirg":
        if not all_bands and band in "rg" and len(bands) >= 3:
            break
        if band in bands:
            continue
        candidates = [row for row in rows if row.get("obs_bandpass", "").lower() == band
                      and row.get("prodtype", "").lower() == "image"]
        best = failure = None
        for row in candidates[:4]:
            try:
                raw = nsc_cutout(archives, downloader, row, ra, dec)
                data = image_fits(raw, sky, "nsc")
                penalty = sharp_outliers(data[0])
                if best is None or penalty < best[0]:
                    best = penalty, data, raw
                if not penalty:
                    break
            except (OSError, ValueError, NoCoverage, StopIteration) as exc:
                failure = str(exc)
        if best is not None:
            _, bands[band], raw = best
            if raw_dir:
                archives.cache.put(raw_dir / f"{key}-nsc-{band}.fits", raw)
        elif failure:
            errors["nsc"] = failure
    return bands, errors

def register_fields(target, inputs, nsc_preview):
    """Register all available filters once against a common astrometric reference."""
    key, ra, dec = target
    anchor = next((s for s in ("ps1", "des", "nsc") if s in inputs), None)
    if not anchor:
        return {}, {}, np.empty((0, 2))
    anchor_band = next(b for b in "ziyrg" if b in inputs[anchor])
    ref = inputs[anchor][anchor_band][0]
    ref_stars = stars(ref)
    prepared, details = {}, {}
    native_nsc = inputs.get("nsc", {})
    if nsc_preview and not set("yzi") <= native_nsc.keys():
        inputs["nsc"] = {**nsc_preview, **native_nsc}
    for survey, bands in inputs.items():
        chart, quality = {}, {}
        preview_refs = [ref_stars]
        if survey == "nsc" and "des" in prepared and not set("yzi") <= native_nsc.keys():
            preview_refs.extend(stars(prepared["des"][b][0], threshold=4.25)
                                for b in "iz" if b in prepared["des"])
        for band, (pixels, ab) in bands.items():
            is_preview = survey == "nsc" and band not in native_nsc
            # Reproject individual legacy previews and verify their parity
            # using field stars. FITS inputs already carry full WCS.
            direction = "archive WCS"
            fit = None
            if is_preview:
                choices = []
                for transpose in (False, True):
                    for sx, sy in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                        plane = (pixels.T if transpose else pixels)[::sy, ::sx]
                        sources = stars(plane, threshold=3.6)
                        for points in preview_refs:
                            trial = register(points, sources, max_shift=20, allow_scale=True)
                            if trial and len(trial[2]) >= 4 and trial[-1] <= 1.4:
                                score = len(trial[2]) - .75 * trial[-1] - .025 * np.linalg.norm(trial[1])
                                choices.append((score, trial, plane, [transpose, sx, sy]))
                if choices:
                    _, fit, pixels, direction = max(choices, key=lambda item: item[0])
            elif (survey, band) != (anchor, anchor_band):
                candidates = [ref_stars]
                if survey != anchor and band in inputs[anchor] and band != anchor_band:
                    candidates.append(stars(inputs[anchor][band][0], threshold=4))
                if survey == "nsc" and "des" in prepared and band in prepared["des"]:
                    candidates.append(stars(prepared["des"][band][0], threshold=4))
                fits = [register(points, stars(pixels, threshold=4 if survey == "nsc" else 5), max_shift=8)
                        for points in candidates]
                fit = max((item for item in fits if item is not None),
                          key=lambda item: len(item[2]) - item[-1], default=None)
            if fit is None:
                if is_preview:
                    continue  # Raw previews have no trustworthy on-sky grid.
                chart[band] = pixels, ab
                quality[band] = {"method": "archive WCS", "source": "science FITS"}
                continue
            scale, shift, match, goal, rms = fit
            chart[band] = warp(pixels, scale, shift), ab
            quality[band] = {"method": "matched field stars", "stars": len(match),
                             "rms_arcsec": round(float(rms)*SCALE, 3),
                             "offset_arcsec": (shift*SCALE).round(3).tolist(), "scale": round(float(scale), 5)}
            quality[band]["source"] = "archive preview" if is_preview else "science FITS"
            if is_preview:
                quality[band]["preview_orientation"] = direction
        if chart:
            prepared[survey], details[survey] = chart, quality

    return prepared, details, ref_stars

def prepare(target, inputs, nsc_preview):
    return render_fields(*register_fields(target, inputs, nsc_preview))

def render_fields(prepared, details, ref_stars, *, rgb=None, band_ratios=False, surveys=None):
    output, descriptions = {}, {}
    for survey, bands in prepared.items():
        if surveys is not None and survey not in surveys:
            continue
        planes, labels, calibration = [], [], {}
        # Pick channels only after registration so comparing filters keeps
        # the same tangent plane, reference stars and astrometric corrections.
        for band in (rgb or "yzirg"):
            if band not in bands:
                continue
            image, ab = bands[band]
            # Prefer a calibrated, deep coadd for each color independently.
            # Never anchor a gain to an uncalibrated plane, or fit one to
            # the candidate itself (which may vary or move between epochs).
            reference = next((s for s in ("des", "ps1", "nsc")
                              if band in prepared.get(s, {}) and prepared[s][band][1]), None)
            gain = None
            if reference and reference != survey:
                ref_image = prepared[reference][band][0]
                points = stars(ref_image)
                points = points[np.linalg.norm(points, axis=1) >= 12]
                gain = display_gain(image, ref_image, points)
                # Reject large empirical changes to an existing zeropoint.
                # Seeing, saturation and low S/N can bias a small aperture.
                if ab and gain is not None:
                    # Shrink the adjustment toward the measured zeropoint.
                    gain = np.sqrt(gain) if .50 <= gain <= 2.0 else None
            if gain is not None:
                description = f"field-star display match to {reference} ({gain:.4g})"
            elif ab:
                gain, description = 1., "archive AB zeropoint"
            else:
                continue
            planes.append(image * gain)
            labels.append(band)
            calibration[band] = description
            if len(planes) == 3:
                break
        if rgb and len(planes) != 3:
            continue  # Do not mislabel a missing or uncalibrated filter.
        if not planes:
            band = next(b for b in "ziyrg" if b in bands)
            labels, planes = [band], [bands[band][0]]
            calibration[band] = "single-band display"
        if len(planes) > 1:
            planes = common_seeing(planes, ref_stars)
        output[survey] = stretch(planes, labels, band_ratios=band_ratios)
        registration = {b: details[survey][b] for b in labels}
        sources = {r["source"] for r in registration.values()}
        descriptions[survey] = {"bands": labels, "registration": registration,
                                "color": calibration, "source": " and ".join(sorted(sources))}
    return output, descriptions

def save_charts(folder, target, images, charts, errors, archives, prior_charts=None, *,
                display=DISPLAY_VERSION, profile=PROFILE):
    prior_charts = prior_charts or {}
    for survey, chart in images.items():
        output = BytesIO()
        chart.save(output, "PNG")
        archives.cache.put(folder / f"{survey}.png", output.getvalue())
    for survey in errors:
        if survey in prior_charts and survey not in charts:
            charts[survey] = prior_charts[survey]
    record = dict(profile=profile, display=display, ra=target[1], dec=target[2], field_arcsec=FOV,
                  charts=charts, retry=errors)
    archives.cache.put(folder / "index.json", json.dumps(record, allow_nan=False).encode())

def vetting_charts(registered):
    """Use the validated color scale for the primary and complementary views."""
    result = {}
    for group, triplets in (("charts", ("yzi",)), ("alternates", ("zrg", "zig"))):
        products = result[group] = {}
        for rgb in triplets:
            images, records = render_fields(*registered, rgb=rgb, band_ratios=True,
                                           surveys=set(registered[0]) - products.keys())
            for survey, chart in records.items():
                products[survey] = (images[survey], {**chart, "product": f"{survey}-{rgb}"})
    return result

def save_vetting_charts(folder, target, products, errors, archives, prior=None):
    record = dict(profile=PROFILE, display=VETTING_DISPLAY, ra=target[1], dec=target[2],
                  field_arcsec=FOV, retry=errors)
    for group, charts in products.items():
        saved = record[group] = {}
        for survey, (image, chart) in charts.items():
            buffer = BytesIO()
            image.save(buffer, "PNG")
            archives.cache.put(folder / f'{chart["product"]}.png', buffer.getvalue())
            saved[survey] = chart
        if prior:
            for survey in errors:
                if survey not in saved and survey in prior[group]:
                    saved[survey] = prior[group][survey]
    archives.cache.put(folder / "index.json", json.dumps(record, allow_nan=False).encode())
    return sum(len(record[group]) for group in products)
