"""Read a spatial subset of a remote uncompressed 2-D FITS image.

Some newly released Euclid mosaics are served by a static cloud host, before
server-side cutouts are available. HTTP ranges avoid downloading the parent.
"""
from urllib.request import Request, urlopen
import math
import numpy as np
from astropy.coordinates import SkyCoord, SkyOffsetFrame
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u


def read_range(url, start, end, timeout=45):
    with urlopen(Request(url, headers={'Range':f'bytes={start}-{end}'}), timeout=timeout) as response:
        if response.status != 206:
            raise RuntimeError('Server ignored Range request; refusing full-image download')
        content_range = response.headers.get('Content-Range','')
        if not content_range.startswith(f'bytes {start}-{end}/'):
            raise RuntimeError(f'Unexpected Content-Range: {content_range}')
        expected = end-start+1
        data = response.read(expected+1)
        if len(data) != expected:
            raise RuntimeError('Incomplete or oversized Range response')
        return data


def remote_fits_cutout(url, ra, dec, size):
    """Return an HDU; support Euclid's uncompressed primary-HDU mosaics only."""
    if not math.isfinite(size) or size <= 0:
        raise ValueError('size must be positive and finite')
    header_bytes = b''
    for offset in range(0, 1024*1024, 2880):
        block = read_range(url, offset, offset+2879)
        header_bytes += block
        if any(block[i:i+8] == b'END     ' for i in range(0,2880,80)):
            break
    else:
        raise RuntimeError('FITS header too large')
    header = fits.Header.fromstring(header_bytes.decode('ascii'))
    if header.get('NAXIS') != 2 or header.get('ZIMAGE',False):
        raise RuntimeError('Range cutouts require an uncompressed 2-D primary image')
    types = {8:'u1',16:'>i2',32:'>i4',64:'>i8',-32:'>f4',-64:'>f8'}
    dtype = np.dtype(types[header['BITPIX']])
    nx, ny = header['NAXIS1'], header['NAXIS2']
    wcs = WCS(header)
    half = size/120
    corners = SkyCoord(lon=np.array([-half,half,half,-half])*u.deg,
                       lat=np.array([-half,-half,half,half])*u.deg,
                       frame=SkyOffsetFrame(origin=SkyCoord(ra,dec,unit='deg'))).icrs
    x,y = wcs.world_to_pixel(corners)
    x0,x1 = max(0,math.floor(min(x)-0.5)), min(nx,math.ceil(max(x)+1.5))
    y0,y1 = max(0,math.floor(min(y)-0.5)), min(ny,math.ceil(max(y)+1.5))
    if x1 <= x0 or y1 <= y0:
        raise RuntimeError('Requested field does not intersect the image')
    width,height = x1-x0,y1-y0
    if width*height*dtype.itemsize > 128*1024*1024:
        raise ValueError('Requested range cutout exceeds 128 MiB; use a smaller finder')
    output = np.empty((height,width), dtype=dtype)
    transferred = len(header_bytes)
    # Short strips amortize HTTP overhead while bounding memory and transfer.
    # Only rows intersecting the finder are read; no entire mosaic is fetched.
    strip_rows = 16
    for row in range(0,height,strip_rows):
        rows = min(strip_rows,height-row)
        start = len(header_bytes)+((y0+row)*nx+x0)*dtype.itemsize
        end = start+((rows-1)*nx+width)*dtype.itemsize-1
        raw = read_range(url,start,end)
        transferred += len(raw)
        output[row:row+rows] = np.ndarray((rows,width),dtype=dtype,buffer=raw,
                                         strides=(nx*dtype.itemsize,dtype.itemsize))
    if header.get('BSCALE',1) != 1 or header.get('BZERO',0) != 0:
        output = output.astype(float)*header.get('BSCALE',1)+header.get('BZERO',0)
        header.pop('BSCALE',None)
        header.pop('BZERO',None)
    header['CRPIX1'] -= x0
    header['CRPIX2'] -= y0
    header['RANGEBYT'] = transferred
    print(f'Euclid range cutout: {width}x{height}, {transferred:,} transferred bytes '
          f'from a {nx}x{ny} parent',flush=True)
    return fits.PrimaryHDU(output,header)
