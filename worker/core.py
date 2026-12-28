from dataclasses import dataclass
from datetime import date, timedelta
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import NamedTemporaryFile
import json
import math
import os
import time
from requests.exceptions import Timeout, ConnectionError, HTTPError
import re

import numpy as np
from PIL import Image
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

import display_scale
import unwise_stretch
import cache_optical_finders as optical
import cache_finder_blinks as blinks

class NoImage(Exception):
    """No usable science pixels for this cutout."""

def write(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        stream.write(payload)
        name = stream.name
    os.replace(name, path)

def put_json(path, obj):
    write(path, json.dumps(obj, allow_nan=False, ensure_ascii=False, default=lambda v: v.item() if isinstance(v,np.generic) else str(v)).encode())

def get_json(path):
    try:
        return json.loads(path.read_bytes())
    except (OSError, ValueError):
        return None

def fetch(url, params=None, *, timeout=28, limit=12_000_000, attempts=2):
    for attempt in range(attempts):
        try:
            return _fetch(url,params,timeout,limit)
        except (Timeout,ConnectionError,HTTPError) as e:
            if attempt+1>=attempts or (isinstance(e,HTTPError) and e.response.status_code not in (429,502,503,504)): raise
            time.sleep(1.5)

def _fetch(url,params,timeout,limit):
    with requests.get(url, params=params, timeout=(8,timeout), stream=True,
                      headers={'User-Agent':'SurveyAtlas/1.0 (astronomical finder cutouts)'}) as r:
        r.raise_for_status()
        if int(r.headers.get('Content-Length') or 0)>limit:
            raise ValueError('Cutout exceeds the size limit')
        began=time.monotonic()
        data = bytearray()
        for part in r.iter_content(65536):
            if time.monotonic()-began>timeout*3:raise Timeout('Archive transfer timed out')
            data.extend(part)
            if len(data) > limit:
                raise ValueError('Cutout exceeds the size limit')
        return bytes(data)

def iso(mjd):
    return (date(1858,11,17)+timedelta(days=int(float(mjd)))).isoformat()

def interval(values):
    values = sorted(set(str(v)[:10] for v in values if v))
    return ' – '.join(dict.fromkeys((values[0],values[-1]))) if values else 'Date unavailable'

@dataclass
class Field:
    target: dict
    folder: Path
    radius: int=25

    def __post_init__(self):
        if not isinstance(self.radius,int) or not 5<=self.radius<=120:
            raise ValueError('Enter a radius from 5 to 120 arcseconds.')
        # Each worker owns one field for its entire lifetime. Set the bundled
        # registered-image builder's grid before any archive threads start.
        optical.configure(self.width)
    @property
    def width(self):return self.radius*2.
    @property
    def unwise_side(self):return max(5,math.ceil(self.width/2.75)|1)
    @property
    def unwise_width(self):return self.unwise_side*2.75
    @property
    def ra(self): return self.target['ra']
    @property
    def dec(self): return self.target['dec']
    @property
    def key(self):
        return str(self.target.get('oid') or int(sha256(str((self.ra,self.dec)).encode()).hexdigest()[:13],16)+1)
    @property
    def target_tuple(self): return self.key,self.ra,self.dec
    @property
    def sky(self): return optical.grid(self.ra,self.dec)

def marker(field, center, width):
    off=optical.position_offset(field.ra,field.dec,*center)
    if off is None or max(abs(v) for v in off)>width*.42:
        raise NoImage('Target outside the usable field')
    return [0.5+v/width for v in off]

def inspect_image(image):
    rgba = np.array(image.convert('RGBA'))
    h,w = rgba.shape[:2]
    if min(h,w)<5:
        raise NoImage('Cutout too small')
    # Native unWISE fields can be only five pixels across.
    dy,dx=max(1,h//10),max(1,w//10)
    center = rgba[h//2-dy:h//2+dy+1,w//2-dx:w//2+dx+1,:]
    if (rgba[:,:,3]>0).mean()<.72 or (center[:,:,3]>0).mean()<.94:
        raise NoImage('Target is in a coverage gap')
    rgb = rgba[:,:,:3]
    if np.max(np.ptp(rgb.reshape(-1,3),axis=0))<4 or np.ptp(center[:,:,:3].astype(float).mean(axis=2))<1:
        raise NoImage('No resolved image structure at the target')
    return image.convert('RGB')

def adjusted(field,card,data):
    if card.get('scaling')==display_scale.VERSION:return card
    with Image.open(BytesIO(data)) as im:
        frames=[]
        for i in range(getattr(im,'n_frames',1)):
            im.seek(i)
            frames.append(im.convert('RGB'))
    frames=display_scale.normalize(frames,card['fov'],card['marker'])
    if len(frames)==1:
        buf=BytesIO()
        frames[0].save(buf,'PNG')
        encoded=buf.getvalue()
    else:
        encoded=blinks.encode(frames)
    return save_media(field,card,encoded,display_scale.VERSION)

def save_media(field,card,encoded,scaling):
    suffix='.gif' if len(card['epochs'])>1 else '.png'
    dest=field.folder/'media'/(sha256(encoded).hexdigest()[:24]+suffix)
    if not dest.exists():write(dest,encoded)
    return {**card,'path':str(dest),'scaling':scaling}

def media(field, key, title, bands, epochs, source, data, *, width=None, center=None, note='', point=None, stretch=None):
    width=width or field.width
    with Image.open(BytesIO(data)) as image:
        count = getattr(image,'n_frames',1)
        if count!=len(epochs): raise ValueError('Frame and epoch counts differ')
        if count>1 and len(set(epochs))!=count: raise ValueError('Epochs are duplicated')
        previous=None
        for frame in range(count):
            image.seek(frame)
            rgb=inspect_image(image)
            if previous is not None and rgb.tobytes()==previous: raise ValueError('Duplicate frame')
            previous=rgb.tobytes()
    card=dict(key=key,title=title,bands=bands,epochs=epochs,source=source,
              fov=width,marker=point or marker(field,center or (field.ra,field.dec),width),note=note)
    if stretch is not None:
        # An RGB or monochrome contrast pass would undo the joint W1/W2 stretch.
        return save_media(field,dict(card,stretch=stretch),data,unwise_stretch.SCALING)
    return adjusted(field,card,data)

def render(field,key,title,frames,bands,epochs,source,**extra):
    if len(frames)>1:
        data=blinks.encode(frames)
    elif frames:
        f=BytesIO()
        frames[0].save(f,'PNG')
        data=f.getvalue()
    else:raise NoImage('No frames to display')
    return media(field,key,title,bands,epochs,source,data,**extra)

def celestial_units(header):
    # Some calibrated archives write the non-standard unit 'degree'.
    for unit in ('CUNIT1','CUNIT2'):
        if str(header.get(unit,'')).lower() in ('degree','degrees'):
            header[unit]='deg'
    return header

def reproject(raw, sky):
    with fits.open(BytesIO(raw), memmap=False) as hdus:
        h=next(h for h in hdus if h.data is not None and h.data.ndim==2 and
               (h.header.get('CTYPE1') or h.header.get('PLTRAH') is not None))
        w=WCS(celestial_units(h.header), fobj=hdus, naxis=2).celestial
        x,y=w.world_to_pixel(sky)
        im=map_coordinates(np.asarray(h.data,dtype='float32'),[y,x],order=1,mode='constant',cval=np.nan)
        if np.isfinite(im).mean()<.78 or not np.isfinite(im[98:102,98:102]).all():
            raise NoImage('Incomplete celestial footprint')
        center=im[95:106,95:106]
        if (np.isfinite(center).mean()<.94 or np.nanmax(center)<=np.nanmin(center) or
                np.nanpercentile(im,99.5)<=np.nanpercentile(im,10)):raise NoImage('Blank science cutout')
        return im, h.header.copy()

def composites(visits,width=None):
    """Scale each filter once across visits, with neutral, low-noise sky."""
    from scipy.ndimage import gaussian_filter
    channels=[[] for _ in visits]
    for planes in zip(*visits):
        stats=[display_scale.sky_rms(p,width or optical.FOV) for p in planes]
        residuals=[p-bg for p,(bg,_) in zip(planes,stats)]
        noise=np.nanmedian([rms for _,rms in stats])
        if not np.isfinite(noise) or noise<=0:raise NoImage('No display contrast')
        for result,p in zip(channels,residuals):
            result.append(np.nan_to_num(p/noise,nan=0.))
    frames=[]
    for planes in channels:
        if len(planes)==2: planes=[planes[0],(planes[0]+planes[1])/2,planes[1]]
        if len(planes)==1: planes=planes*3
        cube=np.stack(planes,axis=-1)
        detail=cube.mean(axis=-1,keepdims=True)
        light=np.clip(44+53*np.arcsinh(detail/3.8),0,248)
        bands=gaussian_filter(cube,(1.25,1.25,0))
        # Soft sky pedestal suppresses spurious chroma in the lowest-S/N pixels.
        pos=np.maximum(0,bands)+3.0
        ratio=np.power(pos/pos.mean(axis=-1,keepdims=True),.72)
        rgb=light*ratio
        rgb/=np.maximum(1,rgb.max(axis=-1,keepdims=True)/255)
        frames.append(Image.fromarray(np.rint(np.clip(rgb,0,255)).astype('uint8')))
    return frames
