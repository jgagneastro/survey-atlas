"""Build local, registered two-epoch survey GIFs from dated science FITS."""

import argparse

import csv

import hashlib

from io import BytesIO

import json

from pathlib import Path

import sys

from astropy.io import fits

from astropy.time import Time

import numpy as np

from PIL import Image

import cache_optical_finders as optical

from mocaviz.local_optical import BLINK_PROFILE, BLINK_SURVEYS, CACHE, blink_manifest, target_folder

import cache_finder_charts as archive

PHASES = ("early", "late")

OPTICAL_RGB = ("yzi", "zrg", "zig")

def observe(raw, survey, band, sky):
    with fits.open(BytesIO(raw), memmap=False) as hdus:
        hdu = next(h for h in hdus if h.data is not None and h.data.ndim == 2)
        header = hdus[0].header.copy()
        header.extend(hdu.header, update=True)
        actual = str(header.get("FILTER", header.get("HIERARCH FPA.FILTER", ""))).strip().lower()
        if actual and actual[0] != band.lower():
            raise optical.NoCoverage(f"wanted {band}, found {actual}")
        mjd = next((header[key] for key in ("MJD-OBS", "MJDOBS", "MJD") if key in header), None)
        if mjd is None and header.get("DATE-OBS"):
            mjd = Time(header["DATE-OBS"], scale="utc").mjd
        if mjd is None or not 40000 <= float(mjd) <= 100000:
            raise optical.NoCoverage("FITS observation date missing")
        if survey == "ps1" and ".stk." in str(header.get("FPA.NAME", "")):
            raise optical.NoCoverage("Pan-STARRS coadd is not a single epoch")
        result = optical.image_fits(raw, sky, survey)
        return result, float(mjd), hashlib.sha256(raw).hexdigest()

def optical_frames(target, survey, rgb, visits, references):
    external = {name: dict(planes) for name, planes in references.items()}
    if "ps1" not in external:
        # Anchor to one fixed WCS image. Its calibrated bands also provide a
        # same-filter comparison for NSC images missing an archive zeropoint.
        external["ps1"] = dict(visits[0])
        external["ps1"].update({b: img for b, img in visits[1].items()
                                if img[1] and not visits[0][b][1]})
    stacks = [optical.register_fields(target, {**external, "nsc": visit}, {}) for visit in visits]
    for band in rgb:
        a, b = [stack[0]["nsc"][band][0] for stack in stacks]
        both = np.isfinite(a) & np.isfinite(b)
        if both.mean() < .60 or not both[96:104, 96:104].all():
            raise optical.NoCoverage(f"{band} has inadequate common coverage")
        for stack in stacks:
            image, calibrated = stack[0]["nsc"][band]
            stack[0]["nsc"][band] = np.where(both, image, np.nan), calibrated
    frames = []
    provenance = []
    for stack in stacks:
        images, metadata = optical.render_fields(*stack, rgb=rgb, band_ratios=True, surveys={"nsc"})
        if "nsc" not in images:
            raise optical.NoCoverage(f"{survey} {rgb} could not be color calibrated")
        frames.append(images["nsc"])
        provenance.append(metadata["nsc"])
    return frames, provenance

def infrared_frames(band, visits, detection_offsets, *, require_source=True):
    reference, moving = (v[band][0] for v in visits)
    stars = optical.stars(reference, threshold=5)
    moving_stars = optical.stars(moving, threshold=5)
    match = optical.register(stars, moving_stars, max_shift=8)
    if match:
        scale, offset, pairs, _, rms = match
        moving = optical.warp(moving, scale, offset)
        astrometry = dict(method="matched field stars", stars=len(pairs), rms_arcsec=rms * optical.SCALE)
    else:
        astrometry = dict(method="archive WCS")
    common = np.isfinite(reference) & np.isfinite(moving)
    if common.mean() < .80 or not common[96:104, 96:104].all():
        raise optical.NoCoverage("inadequate common infrared coverage")
    # The input coordinate or supplied PM prediction must have a >=5-sigma
    # counterpart in both independently dated frames.
    for image, location in zip((reference, moving), detection_offsets):
        points = optical.stars(image, threshold=5)
        if np.max(np.abs(location))>=optical.CENTER-2:
            raise optical.NoCoverage("position outside finder")
        if require_source and not np.any(np.linalg.norm(points - location, axis=1) <= 3.1 / optical.SCALE):
            raise optical.NoCoverage("no significant nearby infrared counterpart in one epoch")
    planes = [np.where(common, i, np.nan) for i in (reference, moving)]
    planes = optical.common_seeing(planes, stars)
    return [optical.stretch([i], band.lower()) for i in planes], [dict(method="archive WCS"), astrometry]

def encode(frames):
    width, height = frames[0].size
    sheet = Image.new("RGB", (width, height * len(frames)))
    for index, frame in enumerate(frames):
        sheet.paste(frame, (0, index * height))
    palette = sheet.quantize(colors=256)
    first, *others = (frame.quantize(palette=palette, dither=Image.Dither.NONE) for frame in frames)
    output = BytesIO()
    first.save(output, "GIF", save_all=True, append_images=others, duration=850, loop=0, disposal=2)
    raw = output.getvalue()
    with Image.open(BytesIO(raw)) as check:
        if check.n_frames != len(frames):
            raise optical.NoCoverage("indistinguishable rendered epochs")
    return raw

def build(target, survey, rgb, raw_visits, references, root, *, min_gap, motion=(0, 0, None)):
    key, ra, dec = target
    sky = optical.grid(ra, dec)
    counts, epochs, hashes = [], [], []
    for raw_bands in raw_visits:
        results = {b: observe(raw_bands[b], survey, b, sky) for b in rgb}
        epochs.append([min(r[1] for r in results.values()), max(r[1] for r in results.values())])
        counts.append({b: r[0] for b, r in results.items()})
        hashes.append({b: r[2] for b, r in results.items()})
    if epochs[1][0] - epochs[0][1] < min_gap or set(hashes[0].values()) & set(hashes[1].values()):
        raise optical.NoCoverage("no independent, separated observing epochs")
    if len(rgb) == 3:
        frames, registration = optical_frames(target, survey, rgb, counts, references)
    else:
        vx, vy, reference_epoch = motion
        velocity = -np.array([vx, vy]) / (1000 * optical.SCALE)
        locations = [velocity * (Time(np.mean(group), format="mjd").jyear - reference_epoch)
                     if reference_epoch is not None else np.zeros(2) for group in epochs]
        frames, registration = infrared_frames(rgb, counts, locations, require_source=survey not in ('ps1','nsc'))
    raw = encode(frames)
    product = f"{survey}-epochs-{hashlib.sha256(raw).hexdigest()[:16]}"
    folder = target_folder(key, root)
    archive.cache.put(folder / f"{product}.gif", raw)
    doc = dict(profile=BLINK_PROFILE, product=product, survey=survey, ra=ra, dec=dec, bands=list(rgb),
               field_arcsec=optical.FOV, mjds=epochs, registration=registration, input_sha256=hashes)
    archive.cache.put(folder / f"{survey}-epochs.json", json.dumps(doc, allow_nan=False).encode())
    return doc

def exposures(survey, target, client):
    _, ra, dec = target
    if survey == "ps1":
        if dec < -31.5:
            return []
        url = archive.url(optical.PS + "ps1filenames.py", ra=ra, dec=dec, filters="yzirg", type="warp")
        lines = client.get(url, limit=2_000_000, timeout=25).decode().splitlines()
        if not lines or "mjd" not in lines[0].split():
            raise ValueError("Pan-STARRS warp listing unavailable")
        rows = []
        for line in lines[1:]:
            row = dict(zip(lines[0].split(), line.split()))
            if row.get("badflag") not in (None, "0") or row.get("type") != "warp":
                continue
            rows.append(dict(band=row["filter"], mjd=float(row["mjd"]), filename=row["filename"]))
        return rows
    return [{**r, "band": r["obs_bandpass"], "mjd": float(r["mjd"])}
            for r in optical.nsc_exposures(archive, client, ra, dec)
            if r.get("mjd") and r["rank"][0] == 0]

def pairs(rows, rgb, min_gap):
    """Rank nearby-in-time filter groups and favor a long baseline between them."""
    candidates = {b: [r for r in rows if r["band"] == b] for b in rgb}
    if not all(candidates.values()):
        return []
    groups = {}
    for pivot in rows:
        if pivot["band"] != rgb[0]:
            continue
        selected = [min(candidates[b], key=lambda r: (abs(r["mjd"] - pivot["mjd"]), r.get("rank", (0, 0))[1]))
                    for b in rgb]
        dates = [r["mjd"] for r in selected]
        span = max(dates) - min(dates)
        if span <= 175:
            groups[tuple(dates)] = (min(dates), max(dates), selected)
    visits = sorted(groups.values(), key=lambda g:g[0])
    choices = []
    for i, (a0, a1, a) in enumerate(visits):
        for b0, b1, b in visits[i+1:]:
            gap = b0 - a1
            if gap >= min_gap:
                score = min(3650, gap) - 4 * ((a1-a0) + (b1-b0))
                choices.append((score, a, b))
    return [(a,b) for _,a,b in sorted(choices, key=lambda p:-p[0])]

def download_visit(survey, target, rows, raw, client):
    oid, ra, dec = target
    sky = optical.grid(ra, dec)
    result = {}
    for row in rows:
        src = row["filename"] if survey == "ps1" else row["exposure"]
        name = hashlib.sha256(src.encode()).hexdigest()[:16]
        path = raw / "exposures" / f'{oid}-{survey}-{row["band"]}-{name}.fits'
        if not path.is_file():
            if survey == "ps1":
                url = archive.url(optical.PS+"fitscut.cgi", ra=ra, dec=dec, red=row["filename"],
                                  size=optical.cutout_side(), format="fits")
                data = client.get(url, limit=16_000_000, timeout=25, missing=True)
            else:
                data = optical.nsc_cutout(archive, client, row, ra, dec)
            archive.cache.put(path, data)
        data = path.read_bytes()
        (plane, _), _, _ = observe(data, survey, row["band"], sky)
        if survey == "nsc" and optical.sharp_outliers(plane):
            raise optical.NoCoverage("sharp detector artifact in NSC frame")
        result[row["band"]] = data
    return result

def run(target, survey, args, client, motion):
    key, ra, dec = target
    local = blink_manifest(key, args.output).get(survey)
    if local and not args.refresh and (ra, dec) == (local["ra"], local["dec"]):
        return True
    sky = optical.grid(ra, dec)
    refs, _ = optical.fetch_inputs(archive, target, args.reference, sky, None) if args.reference else ({}, {})
    bands = OPTICAL_RGB if survey in ("ps1", "nsc") else ("J", "K", "H", "Y")
    errors = []
    for rgb in bands:
        files = [{b: args.raw / f"{key}-{survey}-{phase}-{b}.fits" for b in rgb} for phase in PHASES]
        if not all(f.is_file() for visit in files for f in visit.values()):
            continue
        try:
            build(target, survey, rgb, [{b:f.read_bytes() for b,f in v.items()} for v in files],
                  refs, args.output, min_gap=args.min_gap_days, motion=motion)
            return True
        except (OSError, ValueError, StopIteration, optical.NoCoverage) as e:
            errors.append(str(e))
    if client and survey in ("ps1", "nsc"):
        try:
            rows = exposures(survey, target, client)
            for rgb in bands:
                choices = pairs(rows, rgb, args.min_gap_days)
                # Archive failures have a fixed per-target bound. Keep all
                # downloaded attempts so a later retry does not repeat them.
                for early, late in choices[:3]:
                    try:
                        visits = [download_visit(survey, target, v, args.raw, client) for v in (early, late)]
                        build(target, survey, rgb, visits, refs, args.output, min_gap=args.min_gap_days)
                        return True
                    except (OSError, ValueError, StopIteration, optical.NoCoverage) as e:
                        errors.append(str(e))
        except (OSError, ValueError, KeyError, optical.NoCoverage) as e:
            errors.append(str(e))
    if errors:
        print(f"{key} {survey} skipped: {errors[-1]}", flush=True)
    return False
