"""Build a north-up, native-pixel, two-epoch color GIF from three cached unWISE cutout tarballs."""
import argparse
from dataclasses import dataclass
import gzip
import hashlib
import importlib.util
from io import BytesIO
import json
from pathlib import Path
import re
import struct
import sys
import tarfile

from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import numpy as np
from PIL import Image


PATTERN = re.compile(r"unwise-(\d{4}[pm]\d{3})-w([12])-(img|invvar)-m\.fits(?:\.gz)?")
PLANE_MAX = 16 * 1024 * 1024
GEOMETRY = ("NAXIS1", "NAXIS2", "CTYPE1", "CTYPE2", "CRPIX1", "CRPIX2", "CRVAL1",
            "CRVAL2", "CD1_1", "CD1_2", "CD2_1", "CD2_2", "CDELT1", "CDELT2", "EQUINOX", "RADESYS")


@dataclass
class Plane:
    data: np.ndarray
    header: fits.Header


def load_release(path):
    tiles = {}
    with tarfile.open(path, "r:gz") as archive:
        for entry in archive:
            match = PATTERN.fullmatch(Path(entry.name).name)
            if not match or not entry.isfile() or entry.size > PLANE_MAX:
                continue
            tile, band, kind = match.groups()
            raw = archive.extractfile(entry).read()
            if entry.name.endswith(".gz"):
                with gzip.GzipFile(fileobj=BytesIO(raw)) as f:
                    raw = f.read(PLANE_MAX + 1)
            if len(raw) > PLANE_MAX:
                raise ValueError("Oversize FITS plane")
            with fits.open(BytesIO(raw), memmap=False) as hdus:
                image = hdus[0]
                if image.data is None or image.data.ndim != 2:
                    continue
                if kind == "img" and image.header.get("MAGZP") != 22.5:
                    continue
                tiles.setdefault(tile, {})[int(band), kind] = Plane(image.data.astype(float), image.header.copy())
    return tiles


def grid(ra, dec, side):
    w = WCS(naxis=2)
    w.wcs.crpix = [(side + 1) / 2] * 2
    w.wcs.crval = [ra, dec]
    w.wcs.cdelt = [-2.75 / 3600, 2.75 / 3600]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.radesys = "ICRS"
    y, x = np.indices((side, side))
    return w.pixel_to_world(x, side - 1 - y)


def sample_tile(releases, sky):
    early, old, new = releases
    ref = early[1, "img"].header
    if any(any(p.header.get(k) != ref.get(k) for k in GEOMETRY) for group in releases for p in group.values()):
        raise ValueError("Input planes have different grids")
    # The archive uses EPOCH=-1 for a full-depth coadd. WCSLIB can interpret
    # that legacy FITS keyword as a celestial equinox and infer FK4 year -1.
    celestial = ref.copy()
    celestial.remove("EPOCH", ignore_missing=True)
    if "RADESYS" not in celestial and "EQUINOX" not in celestial:
        celestial["RADESYS"] = "ICRS"
    x, y = (np.rint(p).astype(int) for p in WCS(celestial, naxis=2).world_to_pixel(sky))
    height, width = early[1, "img"].data.shape
    inside = (x >= 0) & (x < width) & (y >= 0) & (y < height)
    x, y = np.clip(x, 0, width-1), np.clip(y, 0, height-1)
    frames = np.full((2, 2, *x.shape), np.nan)
    for b in (1, 2):
        e = early[b, "img"].data[y, x]
        frames[0, b-1] = np.where(inside & np.isfinite(e), e, np.nan)
        i0, w0 = (old[b, k].data[y, x] for k in ("img", "invvar"))
        i1, w1 = (new[b, k].data[y, x] for k in ("img", "invvar"))
        delta = w1-w0
        valid = inside & np.isfinite(i0) & np.isfinite(i1) & np.isfinite(delta) & (delta > 0)
        np.divide(i1*w1-i0*w0, delta, out=frames[1, b-1], where=valid)
    dates = [[min(early[b,"img"].header["MJDMIN"] for b in (1,2)), max(early[b,"img"].header["MJDMAX"] for b in (1,2))],
             [max(old[b,"img"].header["MJDMAX"] for b in (1,2)), max(new[b,"img"].header["MJDMAX"] for b in (1,2))]]
    return frames, dates


def color_frame(flux,limits=None):
    valid = np.isfinite(flux)
    c = flux.shape[1] // 2
    if not valid[:, c-1:c+2, c-1:c+2].all() or valid.mean() < .85:
        raise ValueError("Insufficient valid pixels")
    lower,upper=limits if limits is not None else central_limits(flux[None,...])
    if np.any(upper <= lower):
        raise ValueError("No usable contrast")
    levels = np.where(valid, np.clip((flux-lower)/(upper-lower), 0, 1), 0)
    red = levels[0]
    blue = .2*red + .8*levels[1]
    green = (red+blue)/2
    rgb = np.rint(255*(1-np.stack([red, green, blue], axis=-1))).astype(np.uint8)
    rgb[~np.all(valid, axis=0)] = [54,44,64]
    return Image.fromarray(rgb)


def encode(frames):
    # Full raster + local palette per frame allows a player to pause on either exact frame.
    size = frames[0].size
    header = b"GIF89a"+struct.pack("<HHBBB", *size, 0x70, 0, 0)
    out = bytearray(header + b"\x21\xff\x0bNETSCAPE2.0\x03\x01\x00\x00\x00")
    ranges = []
    for frame in frames:
        still = BytesIO()
        frame.save(still, format="GIF", optimize=False)
        raw = still.getvalue()
        palette_bits = raw[10] & 7
        start = 13+3*(2 << palette_bits)
        assert raw[10] & 128 and raw[start] == 0x2c and raw[start+9] & 128 == 0
        descriptor = raw[start:start+9] + bytes([raw[start+9] | 128 | palette_bits])
        out.extend(b"\x21\xf9\x04\x04\x32\x00\x00\x00")
        begin = len(out)
        out.extend(descriptor + raw[13:start] + raw[start+10:-1])
        ranges.append([begin,len(out)])
    out.append(0x3b)
    return bytes(out), ranges


def central_limits(frames):
    import display_scale
    width=frames.shape[-1]*2.75
    samples=[np.concatenate([display_scale.sample(p,width) for p in band]) for band in frames.transpose(1,0,2,3)]
    lo=np.array([max(-50.,np.min(s)) for s in samples])
    hi=np.array([min(500.,np.max(s)) for s in samples])
    return lo[:,None,None],hi[:,None,None]

def render(releases, ra, dec, side=51):
    sky = grid(ra, dec, side)
    results = []
    issues = []
    for tile in sorted(set.intersection(*(set(r) for r in releases))):
        try:
            flux, dates = sample_tile([r[tile] for r in releases], sky)
            limits=central_limits(flux)
            rgb = [color_frame(im,limits) for im in flux]
        except (ValueError, KeyError) as exc:
            issues.append(str(exc))
            continue
        coverage = np.isfinite(flux).all(axis=1).mean(axis=(1,2))
        results.append((float(coverage.min()), tile, rgb, dates, coverage))
    if not results:
        raise ValueError("No usable common tile: "+", ".join(sorted(set(issues))))
    _, tile, frames, dates, coverage = max(results, key=lambda r:r[0])
    gif, ranges = encode(frames)
    with Image.open(BytesIO(gif)) as check:
        assert check.n_frames == 2 and check.info["loop"] == 0 and check.info["duration"] == 500
        first = np.array(check.convert("RGB"))
        check.seek(1)
        if np.array_equal(first, np.array(check.convert("RGB"))):
            raise ValueError("Identical rendered epochs")
    meta = dict(tile=tile, releases=["neo1","neo5","neo11"], bands=["W1","W2"], size=side, scale=2.75,
                center=[ra,dec], delay_ms=500, ranges=ranges, mjd_bounds=dates,
                dates=["–".join(Time(t,format="mjd").isot[:10] for t in bounds) for bounds in dates],
                years=[round(float(Time(np.mean(b),format="mjd").jyear),5) for b in dates],
                coverage=np.round(coverage,4).tolist(), label="unWISE W1/W2")
    return gif, meta


def fetch_bundles(ra, dec, side, cache):
    """Reuse the installed Vetting archive client's rate limits and HTTP retry handling."""
    import cache_unwise_blinks as client
    if client.ARCHIVE != "https://unwise.me/cutout_fits":
        raise ValueError("Check the Vetting archive endpoint before issuing cutout requests")
    client.SIZE = (int(np.ceil(side*np.sqrt(2)))+4) | 1
    client.MAX_BYTES = max(4*1024*1024, client.SIZE**2*100)
    prefix = hashlib.sha256(f"{ra:.10f},{dec:.10f},{client.SIZE},W12-v1".encode()).hexdigest()[:24]
    cache.mkdir(parents=True, exist_ok=True)
    target = client.Target("finder", 1, ra, dec)
    archive = client.Archive(.45)
    paths = []
    for release in client.RELEASES:
        path = cache / f"{prefix}-{release}.tgz"
        if not path.exists():
            client.write_atomic(path, archive.cutout(target, release))
        paths.append(path)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ra", type=float, required=True)
    parser.add_argument("--dec", type=float, required=True)
    parser.add_argument("--side", type=int, default=51)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--bundles", type=Path, nargs=3, metavar=("NEO1","NEO5","NEO11"))
    inputs.add_argument("--archive-cache", type=Path, help="Retrieve missing bundles from unwise.me into this directory")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not (0 <= args.ra < 360 and -90 <= args.dec <= 90 and 5 <= args.side <= 255 and args.side%2):
        parser.error("Use valid ICRS degrees and an odd output size between 5 and 255")
    paths = args.bundles or fetch_bundles(args.ra, args.dec, args.side, args.archive_cache)
    gif, meta = render([load_release(p) for p in paths], args.ra, args.dec, args.side)
    args.output.write_bytes(gif)
    args.output.with_suffix(".json").write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
