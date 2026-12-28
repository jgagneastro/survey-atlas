from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
from io import BytesIO, StringIO
from itertools import combinations
import re

from astropy.io import fits
from astropy.io.votable import parse
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
import numpy as np
from scipy.ndimage import map_coordinates

from core import NoImage, composites, fetch, interval, iso, render, reproject, write
from query_irsa_missions import _save_cutout, euclid_collections

def ztf(field):
    listing=field.folder/'ztf.csv'
    if not listing.exists():
        raw=fetch('https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',
                  {'POS':f'{field.ra},{field.dec}','ct':'csv','COLUMNS':'filefracday,field,filtercode,ccdid,qid,obsjd,seeing,infobits,maglimit'},timeout=45)
        if b'filefracday' not in raw[:600]:raise ValueError('Invalid ZTF exposure listing')
        write(listing,raw)
    rows=[r for r in csv.DictReader(StringIO(listing.read_text())) if r['infobits']=='0' and float(r['seeing'])<3.5]
    if not rows: raise NoImage('No usable ZTF exposures')
    byband=defaultdict(list)
    for row in rows:
        row['mjd']=float(row['obsjd'])-2400000.5
        byband[row['filtercode']].append(row)
    def retrieve(r):
        d=r['filefracday']
        name=f"ztf_{d}_{int(r['field']):06}_{r['filtercode']}_c{int(r['ccdid']):02}_o_q{r['qid']}_sciimg.fits"
        path=field.folder/'ztf'/name
        if not path.exists():
            raw=fetch(f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{d[:4]}/{d[4:8]}/{d[8:]}/{name}',
                      {'center':f'{field.ra},{field.dec}','size':f'{max(40,field.width*1.6):g}arcsec','gzip':'false'})
            plane,h=reproject(raw,field.sky)
            write(path,raw)
        else:plane,h=reproject(path.read_bytes(),field.sky)
        return plane*10**(-.4*(float(h['MAGZP'])-25))
    for bands in [('zi','zr','zg'),('zr','zg'),('zi','zr'),('zi','zg'),('zi',),('zr',),('zg',)]:
        if not all(b in byband for b in bands):continue
        visits=[]
        for r in byband[bands[0]]:
            group=[r]+[min(byband[b],key=lambda a:abs(a['mjd']-r['mjd'])) for b in bands[1:]]
            dates=[a['mjd'] for a in group]
            if max(dates)-min(dates)>8:continue
            visits.append((min(dates),max(dates),group))
        visits.sort(key=lambda g:g[0])
        if not visits:continue
        for first,last in zip(visits[:5],reversed(visits[-5:])):
            if last[0]-first[1]<1:continue
            try:
                groups=[first,last]
                with ThreadPoolExecutor(3) as pool:
                    planes=[list(pool.map(retrieve,v[2])) for v in groups]
                return render(field,'ztf','ZTF',composites(planes),' / '.join(b[1] for b in bands),
                              [interval([iso(v[0]),iso(v[1])]) for v in groups],'IRSA · calibrated science exposures')
            except (NoImage,KeyError,ValueError,OSError):continue
    raise NoImage('No usable coincident filter sets')

def sia(field,collections,file):
    path=field.folder/file
    if not path.exists():
        q=[('COLLECTION',v) for v in collections]+[('POS',f'CIRCLE {field.ra} {field.dec} {field.width/3600/np.sqrt(2)}'),('MAXREC','10000')]
        raw=fetch('https://irsa.ipac.caltech.edu/SIA',q,timeout=55,limit=30_000_000)
    else:raw=path.read_bytes()
    doc=parse(BytesIO(raw))
    if any(i.name=='QUERY_STATUS' and i.value in ('ERROR','OVERFLOW') for r in doc.resources for i in r.infos):
        raise ValueError('Incomplete IRSA observation index')
    table=doc.get_first_table().to_table(use_names_over_ids=True)
    if not path.exists():write(path,raw)
    return table

def euclid(field):
    table=sia(field,euclid_collections(),'euclid.xml')
    bands={}
    folder=field.folder/'euclid'
    folder.mkdir(exist_ok=True)
    for r in sorted(table,key=lambda r:((float(r['s_ra'])-field.ra)*np.cos(np.deg2rad(field.dec)))**2+(float(r['s_dec'])-field.dec)**2):
        url=str(r['access_url'])
        if '/euclid/dr1/' not in url or 'BGSUB' not in url:continue
        match=re.search(r'MOSAIC-(?:NIR-)?(VIS|Y|J|H)',url)
        if match:bands.setdefault(match[1],(url,r))
    if not bands:raise NoImage('Outside Euclid DR1 mosaic coverage')
    planes=[];used=[];dates=[]
    for b in ['H','J','Y','VIS']:
        if b not in bands:continue
        url,row=bands[b]
        dest=folder/(b+'.fits')
        if not dest.exists() and not _save_cutout((url,str(dest),'Euclid '+b,field.ra,field.dec,max(.5,field.width*1.44/60))):continue
        try:plane,_=reproject(dest.read_bytes(),field.sky)
        except NoImage:continue
        used.append(b);planes.append(plane)
        if len(planes)<=3 and not np.ma.is_masked(row['t_min']):dates.extend([iso(row['t_min']),iso(row['t_max'])])
        # Retain VIS in the inspector even when all three NIR bands exist.
    if not planes:raise RuntimeError('Euclid cutouts unavailable')
    return render(field,'euclid','Euclid DR1',composites([planes[:3]]),' / '.join(used[:3]),[interval(dates)],'IRSA · DR1 mosaic')

def spx_plane(raw,field):
    with fits.open(BytesIO(raw)) as f:
        h=f['IMAGE']
        w=WCS(h.header,fobj=f,naxis=2).celestial
        px,py=w.world_to_pixel(SkyCoord(field.ra*u.deg,field.dec*u.deg))
        sw=WCS(h.header,fobj=f,key='W')
        # The alternate wavelength WCS expects raw (undistorted detector-index) inputs.
        lam,width=map(float,sw.wcs_pix2world([[float(px),float(py)]],0)[0])
        x,y=w.world_to_pixel(field.sky)
        a=np.asarray(h.data,dtype='float32').copy()
        a[(np.asarray(f['FLAGS'].data,dtype='int64') & 0xffff)!=0]=np.nan
        plane=map_coordinates(a,[y,x],order=1,mode='constant',cval=np.nan)
        if not np.isfinite(plane[97:103,97:103]).all() or np.isfinite(plane).mean()<.82:raise NoImage('Flagged LVF cutout')
    return plane,lam,width

def spherex(field):
    table=sia(field,['spherex_dr1','spherex_qr3'],'spx.xml')
    bands=defaultdict(list)
    for row in table:
        match=re.search(r'D([1-6])_spx_',str(row['access_url']))
        if not match:continue
        # Match footprint corners before requesting small cutouts. Final band
        # agreement is checked using the WCS-WAVE table at the target pixel.
        values=np.fromstring(str(row['s_region']).split('ICRS')[-1],sep=' ')
        if values.size==10 and np.allclose(values[-2:],values[:2]): values=values[:8]
        if values.size!=8:continue
        v=values.reshape((4,2));v[:,0]=((v[:,0]-field.ra+180)%360-180)*np.cos(np.deg2rad(field.dec))
        v[:,1]-=field.dec
        bands[int(match[1])].append((float(row['t_min']),v,str(row['access_url'])))
    if not bands:raise NoImage('No indexed SPHEREx exposures')
    def image(row):
        dt,_,url=row
        dest=field.folder/'spx'/(sha256(url.encode()).hexdigest()[:18]+'.fits')
        raw=dest.read_bytes() if dest.exists() else fetch(url,dict(center=f'{field.ra},{field.dec}deg',size=f'{max(1.25,field.width*1.5/60):g}arcmin',gzip='false'),timeout=30)
        plane,lam,width=spx_plane(raw,field)
        if not dest.exists():write(dest,raw)
        return plane,lam,width
    def pick(b):
        rows=sorted(bands[b],key=lambda v:v[0])
        if len(rows)<2:return None
        start=rows[0][0];end=rows[-1][0]
        pairs=sorted(((np.mean((a[1]-z[1])**2),i,j) for i,a in enumerate(rows) for j,z in enumerate(rows)
                      if a[0]-start<38 and end-z[0]<38 and z[0]-a[0]>40))
        for _,i,j in pairs[:4]:
            a,z=rows[i],rows[j]
            try:
                left,right=image(a),image(z)
                if abs(left[1]-right[1])<min(left[2],right[2])*.8:
                    return (a[0],left),(z[0],right)
            except (NoImage,ValueError,KeyError,OSError):continue
        return None
    with ThreadPoolExecutor(3) as pool: pairs=list(pool.map(pick,[3,2,1]))
    pairs=[p for p in pairs if p]
    if not pairs:raise NoImage('Insufficient wavelength-matched LVF visits')
    # Use the largest compatible subset. A mismatched third channel must
    # not hide a valid monochrome or two-band comparison.
    for n in range(len(pairs),0,-1):
        chosen=next((p for p in combinations(pairs,n) if max(v[0][0] for v in p)<min(v[1][0] for v in p)
                     and all(np.ptp([v[i][0] for v in p])<=45 for i in (0,1))),None)
        if chosen:
            pairs=chosen
            break
    visits=list(zip(*pairs))
    windows=[(min(v[0] for v in g),max(v[0] for v in g)) for g in visits]
    if windows[0][1]>=windows[1][0] or any(b-a>45 for a,b in windows):raise NoImage('LVF visits do not form disjoint windows')
    frames=composites([[v[1][0] for v in group] for group in visits])
    wavelengths=[(a[1][1]+b[1][1])/2 for a,b in pairs]
    return render(field,'spherex','SPHEREx',frames,' / '.join(f'{v:.2f}' for v in wavelengths)+' μm',
                  [interval([iso(a),iso(b)]) for a,b in windows],'IRSA · wavelength-matched LVF cutouts',
                  note='Central wavelengths at target · 6.15″ pixels')
