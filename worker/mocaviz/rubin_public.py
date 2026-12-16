"""Read public Rubin template/science comparisons from the local review queue."""
from datetime import datetime
from hashlib import sha256
from io import BytesIO
import json
import math
import os
from pathlib import Path
import re

from PIL import Image

from .local_optical import position_offset

DEFAULT_ROOT = Path.home() / "Documents/Vetting/Finder Charts/Build/Rubin Public/products"
PRODUCT = re.compile(r"rubin-([yzirg]{1,3})-[0-9a-f]{16}")


def _catalog_position(root, key, adopted):
    """A lookup may use the catalog's older position instead of the adopted reference."""
    try:
        row = json.loads((root / "app_positions.json").read_bytes())[key]
        if row["adopted"] == adopted:
            a, d = map(float, row["catalog"])
            if 0 <= a < 360 and -90 <= d <= 90:
                return [a, d]
    except (OSError, ValueError, TypeError, KeyError, OverflowError):
        pass
    return None


def read_comparison(oid, root=None):
    """Return a checked comparison and its path. No assumptions about template dates."""
    key = str(oid)
    if not re.fullmatch(r"[1-9][0-9]{0,17}", key):
        return None
    base = Path(root if root is not None else os.environ.get("MOCA_RUBIN_PUBLIC_CACHE", DEFAULT_ROOT))
    folder = base / key[-3:].zfill(3) / key
    try:
        record = json.loads((folder / "review.json").read_bytes())
        product = Path(record["file"]).stem
        match = PRODUCT.fullmatch(product)
        if not match or record["file"] != product + ".gif" or record["target_id"] != key:
            return None
        filters = record["filters"]
        bands = list(match[1])
        if (record["product"] != "template-science" or record["width_arcsec"] != 4
                or record["frames"] != ["template", "science"] or record["bands"] != match[1]
                or len(set(bands)) != len(bands) or [f["band"] for f in filters] != bands):
            return None
        ra, dec = map(float, record["center_deg"])
        anchor = list(map(float, record["target_anchor_deg"]))
        expected = list(map(float, filters[0]["expected_deg"]))
        for a, d in ((ra, dec), anchor, expected):
            if not (0 <= a < 360 and -90 <= d <= 90):
                return None
        offset = position_offset(*expected, ra, dec)
        if not offset or max(map(abs, offset)) >= 2:
            return None
        path = folder / record["file"]
        if path.stat().st_size > 2000000:
            return None
        raw = path.read_bytes()
        digest = sha256(raw).hexdigest()
        if record["sha256"] != digest or not product.endswith("-" + digest[:16]):
            return None
        with Image.open(BytesIO(raw)) as im:
            if im.format != "GIF" or im.size != (400, 400) or im.n_frames != 2 or im.info.get("loop") != 0:
                return None
            for index in range(2):
                im.seek(index)
                if im.info.get("duration") != 850:
                    return None
                im.load()
        dates = sorted({datetime.fromisoformat(i["utc"]).date().isoformat() for i in filters})
        span = " – ".join(dict.fromkeys([dates[0], dates[-1]]))
        epochs = ["Template (undated)", span]
        marker = [.5 + x/4 for x in offset]
        warning = record["review"] != "close predicted position"
        title = "Rubin candidate" if warning else "Rubin alert"
        source = "Public Rubin alert via Fink. Archive WCS. The crosshair marks the expected science position."
        if warning:
            source += " Check the association."
        return (dict(survey="rubin", title=title, product=product, bands=bands, field_arcsec=4,
                     epochs=epochs, ra=ra, dec=dec, marker=marker, anchor=anchor,
                     expected=expected, catalog=_catalog_position(base, key, anchor),
                     source=source, comparison=True, candidate=warning), path)
    except (OSError, ValueError, TypeError, KeyError, IndexError, AttributeError, OverflowError, EOFError):
        return None


def matches(chart, ra, dec, tolerance=1.5):
    for center in (chart["anchor"], chart["expected"], chart.get("catalog")):
        if center is None:
            continue
        delta = position_offset(ra, dec, *center)
        if delta and math.hypot(*delta) <= tolerance:
            return True
    return False
