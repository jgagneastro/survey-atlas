"""Display registered unWISE frames using common gains in W1 and W2."""
import numpy as np
from PIL import Image

RENDERER = "unwise-center-shared-v1"
MODE = "hybrid"
SCALING = f"{RENDERER}-{MODE}"


def display_levels(frames, reference=None):
    """Input axes are epoch, W1/W2, y, x. Invalid data are NaN."""
    flux = np.asarray(frames, dtype=float)
    if flux.ndim != 4 or flux.shape[:2] != (2, 2):
        raise ValueError("Expected two W1/W2 epochs")
    valid = np.isfinite(flux).all(axis=1)
    ny, nx = valid.shape[1:]
    cy, cx = ny//2, nx//2
    if (not valid[:, cy-1:cy+2, cx-1:cx+2].all() or
            valid.mean(axis=(1, 2)).min() < .85):
        raise ValueError("Insufficient paired W1/W2 coverage")
    masked = np.where(valid[:, None], flux, np.nan)
    if reference is None:
        reference = estimate_stretch(masked, valid, cy, cx)
    # A cached native stamp and the on-demand TAN grid may differ at their
    # edges. Retain the blink's sky and limits in the single-band views.
    sky = np.asarray(reference["sky"], dtype=float)
    low, high = float(reference["low"]), float(reference["high"])
    if (sky.shape != (2, 2) or not np.all(np.isfinite(sky)) or
            not low < 0 < high or not np.isfinite(high-low)):
        raise ValueError("Invalid unWISE display limits")
    x = masked - sky[:, :, None, None]

    # Use the same highlight compression in both bands at each pixel.
    peak = x.max(axis=1, keepdims=True)
    knee = .72 * high
    excess = np.maximum(peak-knee, 0)
    gain = (knee + excess/(1+excess/(high-knee))) / np.maximum(peak, knee)
    x *= gain
    levels = np.clip((np.where(valid[:, None], x, 0)-low)/(high-low), 0, 1)
    return levels, valid, reference


def estimate_stretch(masked, valid, cy, cx):
    ny, nx = valid.shape[1:]
    sky = np.nanmedian(masked, axis=(2, 3), keepdims=True)
    x = masked - sky
    mad = 1.4826 * np.nanmedian(np.abs(x), axis=(2, 3))
    noise = float(np.median(mad.max(axis=1)))
    # Estimate one high level. The Gaussian is used only for the quantile,
    # never multiplied into the pixels, so moving sources do not fade radially.
    row, col = np.indices((ny, nx))
    r2 = (col-cx)**2 + (row-cy)**2
    sample = valid & (r2 <= 6**2)
    peaks = x.max(axis=1)[sample]
    weights = np.broadcast_to(np.exp(-.5*r2/2.5**2), valid.shape)[sample]
    order = np.argsort(peaks)
    weights = weights[order]
    quantile = float(np.interp(.98*weights.sum(), weights.cumsum()-.5*weights, peaks[order]))
    from astropy.visualization import ZScaleInterval
    _, zhigh = ZScaleInterval(n_samples=x.size).get_limits(x[np.isfinite(x)])
    central = max(quantile, 4*noise)
    high = max(.60*central, min(float(zhigh), central), 4*noise)
    low = -.20*high
    if high <= 0 or not np.isfinite(high-low):
        raise ValueError("No measurable contrast")

    return dict(renderer=RENDERER, mode=MODE, sky=sky[:, :, 0, 0].tolist(),
                low=low, high=high, noise=noise, units="Vega nanomaggies per pixel")


def color_frames(levels, valid):
    red, w2 = levels[:, 0], levels[:, 1]
    blue = .2*red + .8*w2
    rgb = np.rint(255*(1-np.stack((red, (red+blue)/2, blue), axis=-1))).astype("uint8")
    rgb[~valid] = [54, 44, 64]
    return [Image.fromarray(frame) for frame in rgb]
