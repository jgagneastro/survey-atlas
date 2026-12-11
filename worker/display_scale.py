"""Central aperture statistics for finder display only. Input FITS are immutable."""
import numpy as np
from PIL import Image

RADIUS=10.0
VERSION='aperture10-v1'

def aperture(shape,width,center=(.5,.5)):
    h,w=shape[:2]
    y,x=np.ogrid[:h,:w]
    return (((x+.5)/w-center[0])*width)**2+(((y+.5)/h-center[1])*width)**2<=RADIUS**2

def sample(a,width,center=(.5,.5)):
    """Fall back to the whole plane only when the aperture cannot set a scale."""
    mask=aperture(a.shape,width,center)
    core=a[mask]
    good=core[np.isfinite(core)]
    if good.size>=12 and good.size>=.5*core.size and np.ptp(good)>0:return good
    return a[np.isfinite(a)]

def sky_rms(a,width):
    flat=sample(a,width)
    bg=np.median(flat)
    mad=np.median(np.abs(flat-bg))
    if not np.isfinite(mad) or mad<=0:
        flat=a[np.isfinite(a)]
        bg=np.median(flat)
        mad=np.median(np.abs(flat-bg))
    return bg,1.4826*mad

def display_stats(cube,width):
    channels=[sky_rms(cube[...,i],width) for i in range(cube.shape[-1])]
    sky,noise=np.array(channels).T
    return sky,np.maximum(noise,1e-12)

def normalize(images,width,center=(.5,.5),negative=False):
    """One luminance transfer for all epochs, preserving RGB channel ratios.

    This also works for archive JPEGs/PNGs and previously rendered cache files,
    where linear upstream measurements are unavailable. Keep saturated stars
    and dark masked pixels at the endpoints of the display range.
    """
    rgb=np.asarray([np.asarray(im.convert('RGB'),dtype=np.float32) for im in images])
    if negative:rgb=255-rgb
    level=rgb.max(axis=-1)
    values=np.concatenate([sample(frame,width,center) for frame in level])
    if values.size<12:return images
    low,hi=np.percentile(values,[1.,99.7])
    if hi-low<3:return images
    # Anchor the lower tail above black, leave headroom above the inner peak.
    # Restrict gain on highly quantized mosaics with very few distinct levels.
    gain=np.clip(190./(hi-low),.7,28.)
    target=18+(level-low)*gain
    target=np.where(target>208,208+47*np.tanh((target-208)/47),target)
    target=np.clip(target,0,255)
    out=rgb*(target/np.maximum(level,1))[...,None]
    if negative:out=255-out
    return [Image.fromarray(np.uint8(np.clip(np.rint(a),0,255))) for a in out]
