"""Read a spatial subset of a remote uncompressed 2-D FITS image.

HTTP ranges avoid downloading the parent when Euclid or CADC server-side
cutouts are unavailable.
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


def remote_fits_cutout(url, ra, dec, size, *, compact=False):
    """Return a 2-D primary HDU. Use larger strips for compact detectors."""
    if not math.isfinite(size) or size <= 0:
        raise ValueError('size must be positive and finite')
    header_bytes = b''
    chunk = 2880 * (8 if compact else 1)
    timeout = 10 if compact else 45
    for offset in range(0, 1024*1024, chunk):
        block = read_range(url, offset, offset+chunk-1, timeout=timeout)
        end_card = next((i for i in range(0,chunk,80) if block[i:i+8] == b'END     '), None)
        if end_card is not None:
            header_bytes += block[:(end_card//2880+1)*2880]
            break
        header_bytes += block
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
    transferred = offset+chunk
    # Short strips amortize HTTP overhead while bounding memory and transfer.
    # Only rows intersecting the finder are read; no entire mosaic is fetched.
    strip_rows = min(256, max(1, 2_000_000//(nx*dtype.itemsize))) if compact else 16
    if compact and height*nx*dtype.itemsize > 24_000_000:
        raise ValueError('Detector strips exceed the transfer limit')
    for row in range(0,height,strip_rows):
        rows = min(strip_rows,height-row)
        start = len(header_bytes)+((y0+row)*nx+x0)*dtype.itemsize
        end = start+((rows-1)*nx+width)*dtype.itemsize-1
        raw = read_range(url,start,end,timeout=timeout)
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
    print(f'FITS range cutout: {width}x{height}, {transferred:,} transferred bytes '
          f'from a {nx}x{ny} parent',flush=True)
    return fits.PrimaryHDU(output,header)
