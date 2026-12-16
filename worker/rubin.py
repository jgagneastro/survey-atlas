"""Pass through the existing calibrated display without applying the Atlas stretch again."""
from core import save_media
from mocaviz.rubin_public import matches, read_comparison


def rubin_card(field):
    result = read_comparison(field.target.get("oid"))
    if result is None:
        return None
    chart, path = result
    if not matches(chart, field.ra, field.dec):
        return None
    card = dict(key="rubin", title=chart["title"]+" · 4″", bands=" / ".join(chart["bands"]),
                epochs=chart["epochs"], source=chart["source"], fov=4.0, marker=chart["marker"],
                note=chart["source"]+" Use the template for visual inspection only.")
    return save_media(field, card, path.read_bytes(), "rubin-public-comparison-v1")
