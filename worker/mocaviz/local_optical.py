"""Read precomputed, registered optical charts without contacting a survey."""

from datetime import date, timedelta
import json
import math
import os
from pathlib import Path
import re

CACHE = Path(os.environ.get("MOCA_LOCAL_OPTICAL_CACHE",
    str(Path.home() / "Documents/Vetting/Finder Charts/Registered")))
SURVEYS = {"ps1": "Pan-STARRS", "nsc": "NSC DR2", "des": "DES DR2"}
PROFILE = "optical-yzi-tan-50as-v1"
VETTING_DISPLAY = "band-ratios-v1"
TRIPLETS = {"charts": ("yzi",), "alternates": ("zrg", "zig")}
BLINK_SURVEYS = {"ps1": "Pan-STARRS DR2", "nsc": "NSC DR2", "uhs": "UHS", "ukidss": "UKIDSS"}
BLINK_PROFILE = "survey-epochs-tan-50as-v1"
BLINK_PRODUCT = re.compile(r"(ps1|nsc|uhs|ukidss)-epochs-[0-9a-f]{16}")
TARGET_ID = re.compile(r"(?:moshpit-|strum-)?[1-9][0-9]{0,17}")


def target_folder(target_id, root=None):
    key = str(target_id)
    if not TARGET_ID.fullmatch(key):
        return None
    return (CACHE if root is None else root) / f"{int(key.rsplit('-', 1)[-1]) % 1000:03}" / key


def position_offset(ra, dec, center_ra, center_dec):
    """TAN offsets in arcseconds, increasing toward image right and down."""
    a, d, d0 = map(math.radians, (ra - center_ra, dec, center_dec))
    den = math.sin(d) * math.sin(d0) + math.cos(d) * math.cos(d0) * math.cos(a)
    if den <= 0:
        return None
    scale = math.degrees(1) * 3600 / den
    return (-scale * math.cos(d) * math.sin(a),
            -scale * (math.cos(d0) * math.sin(d) - math.sin(d0) * math.cos(d) * math.cos(a)))


def manifest(target_id, root=None):
    folder = target_folder(target_id, root)
    if folder is None:
        return None
    try:
        record = json.loads((folder / "index.json").read_text())
        if record["profile"] != PROFILE:
            return None
        for group, triplets in TRIPLETS.items():
            products = {}
            for survey, chart in record.get(group, {}).items():
                if survey not in SURVEYS:
                    continue
                product = chart.get("product", survey)
                if product == survey and group == "charts":
                    pass  # Previously generated charts use the survey name alone.
                elif product not in {f"{survey}-{rgb}" for rgb in triplets}:
                    continue
                if (folder / f"{product}.png").is_file():
                    products[survey] = {**chart, "product": product}
            record[group] = products
        return record
    except (OSError, ValueError, TypeError, KeyError, AttributeError):
        return None


def chart_path(target_id, product):
    survey = product.split("-", 1)[0]
    if survey not in SURVEYS:
        return None
    record = manifest(target_id)
    if not record:
        return None
    for group in TRIPLETS:
        chart = record[group].get(survey)
        if chart and (chart["product"] == product or (group == "charts" and product == survey)):
            return target_folder(target_id) / f'{chart["product"]}.png'
    return None


def blink_manifest(target_id, root=None, field_arcsec=50.):
    """Read independent sidecars so static and animation builders can run together."""
    folder = target_folder(target_id, root)
    if folder is None:
        return {}
    results = {}
    for survey, title in BLINK_SURVEYS.items():
        try:
            record = json.loads((folder / f"{survey}-epochs.json").read_text())
            if record["profile"] != BLINK_PROFILE or record["survey"] != survey:
                continue
            product = record["product"]
            match = BLINK_PRODUCT.fullmatch(product)
            if not match or match[1] != survey or not (folder / f"{product}.gif").is_file():
                continue
            ra, dec = record["ra"], record["dec"]
            if not (0 <= ra < 360 and -90 <= dec <= 90 and record["field_arcsec"] == field_arcsec):
                continue
            (first, middle), (last, end) = record["mjds"]
            if not (40000 <= first <= middle < last <= end <= 100000):
                continue
            bands = record["bands"]
            if not (bands in (["y", "z", "i"], ["z", "r", "g"], ["z", "i", "g"]) if survey in ("ps1", "nsc")
                    else len(bands) == 1 and bands[0] in ("Y", "J", "H", "K")):
                continue
            def iso(mjd):
                return (date(1858, 11, 17) + timedelta(days=int(mjd))).isoformat()
            epochs = ["–".join(dict.fromkeys((iso(a), iso(b)))) for a, b in record["mjds"]]
            results[survey] = {**record, "title": title, "epochs": epochs}
        except (OSError, ValueError, TypeError, KeyError, AttributeError, OverflowError):
            continue
    return results


def blink_path(target_id, product, root=None):
    match = BLINK_PRODUCT.fullmatch(product)
    if not match:
        return None
    blink = blink_manifest(target_id, root).get(match[1])
    if blink and blink["product"] == product:
        return target_folder(target_id, root) / f"{product}.gif"
    return None


def matching_blinks(target_id, ra, dec, *, tolerance=1.5):
    try:
        ra, dec = float(ra), float(dec)
    except (ValueError, TypeError):
        return {}
    if not (math.isfinite(ra) and -90 <= dec <= 90):
        return {}
    result = {}
    for survey, blink in blink_manifest(target_id).items():
        offset = position_offset(ra, dec, blink["ra"], blink["dec"])
        if offset is not None and math.hypot(*offset) <= tolerance:
            result[survey] = {**blink, "marker": [0.5 + delta / blink["field_arcsec"] for delta in offset],
                              "url": f'/local-optical/{target_id}/{blink["product"]}.gif'}
    return result


def media_manifest(target_id):
    record = manifest(target_id)
    blinks = blink_manifest(target_id)
    if record is None and not blinks:
        return None
    return {**(record or {"charts": {}, "alternates": {}}), "blinks": blinks}
