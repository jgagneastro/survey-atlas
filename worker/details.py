"""Stream independently acquired single-band planes for the opened survey."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import sys
from urllib.parse import urlsplit
import xml.etree.ElementTree as ET

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

import filters
import layers
import observations as obs
import surveys as s
from core import (NoImage, fetch, get_json, put_json, iso, interval, render,
                  reproject, write, inspect_image, composites)
from missions import spx_plane

def cached_bytes(path, url, params, validate, timeout=17):
    if path.exists():
        try:return validate(path.read_bytes())
        except Exception:pass
    raw=fetch(url,params,timeout=timeout)
    result=validate(raw)
    write(path,raw)
    return result

def one_band(field,identifier):
    # A service-generated single-filter preview is useful when that HiPS
    # publishes only 8-bit tiles. Never extract channels of a colour mosaic.
    key=sha256(identifier.encode()).hexdigest()[:20]
    root=field.folder/'bands'
    params=dict(hips=identifier,ra=field.ra,dec=field.dec,width=200,height=200,
                fov=field.width/3600,coordsys='icrs',projection='TAN',rotation_angle=0)
    def png(data):
        with Image.open(BytesIO(data)) as im:
            return inspect_image(im).convert('L').convert('RGB')
    def sci(data):return mono(reproject(data,field.sky)[0])
    options=[('fits',sci),('png',png)]
    for fmt,_ in options:
        path=root/(key+'.'+fmt)
        if path.exists():
            try:return (sci if fmt=='fits' else png)(path.read_bytes()),fmt
            except Exception:pass
    failure=None
    for fmt,decoder in options:
        for host in ('alasky','alaskybis'):
            try:
                im=cached_bytes(root/(key+'.'+fmt),f'https://{host}.cds.unistra.fr/hips-image-services/hips2fits',
                                dict(params,format=fmt),decoder)
                return im,fmt
            except Exception as exc:
                if isinstance(exc,NoImage):break
                failure=exc
                if fmt=='fits' and getattr(getattr(exc,'response',None),'status_code',0) in (400,404,422):break
    raise failure or NoImage('Single-band image unavailable')

def mono(plane,width=None):
    a=np.asarray(plane,dtype=float)
    h,w=a.shape
    if np.isfinite(a).mean()<.72 or not np.isfinite(a[h//2,w//2]):raise NoImage('Incomplete plane')
    if np.nanstd(a)==0:raise NoImage('Blank plane')
    return composites([[a]],width)[0].convert('L').convert('RGB')

def viewer_planes(field,layer):
    path=field.folder/'bands'/(layer+'.fits')
    params=dict(layer=layer,ra=field.ra,dec=field.dec,size=200,pixscale=field.width/200)
    if layer.endswith('-griz'):params['bands']='griz'
    def parse(raw):
        with fits.open(BytesIO(raw),memmap=False) as a:
            h=a[0].header
            cube=a[0].data if a[0].data.ndim==3 else a[0].data[None,...]
            bands=h.get('BANDS','').strip()
            wcs=WCS(h,naxis=2).celestial
            x,y=wcs.world_to_pixel(field.sky)
            coords=np.array([y,x]).round(6)
            out={}
            for i,plane in enumerate(cube):
                b=h.get('BAND'+str(i),bands[i:i+1])
                if layer=='vlass1.2':b='2–4 GHz'
                if not b:continue
                pixels=map_coordinates(plane.astype(float),coords,order=1,mode='constant',cval=np.nan)
                try:out[b]=mono(pixels)
                except NoImage:out[b]=None
            if not out:raise NoImage('No filter metadata')
            return out
    return cached_bytes(path,'https://legacysurvey.org/viewer/fits-cutout',params,parse,timeout=36)

def jplus(field):
    url='https://archive.cefca.es/catalogues/vo/siap/jplus-dr4'
    root=cached_bytes(field.folder/'bands'/'jplus.xml',url,dict(POS=f'{field.ra},{field.dec}',SIZE=f'{field.width*1.08/3600:.9f}',FORMAT='image/fits'),ET.fromstring)
    labels=[n.get('name') for n in root.findall('.//{*}FIELD')]
    rows=[dict(zip(labels,[n.text for n in tr])) for tr in root.findall('.//{*}TR')]
    def load(row):
        url=row['Url']
        if urlsplit(url).hostname!='archive.cefca.es' or not url.startswith('https://'):raise NoImage('Unexpected host')
        date=iso(row['Image_MJDateObs']) if row.get('Image_MJDateObs') else 'Coadd'
        file=field.folder/'bands'/(sha256(url.encode()).hexdigest()[:20]+'.fits')
        image=cached_bytes(file,url,None,lambda raw:mono(reproject(raw,field.sky)[0]))
        return row['BandPass'],date,image,row['Name'].split(' FITS')[0]
    rows=[r for r in rows if ' FITS cutout' in r['Name']]
    order=['iSDSS','rSDSS','gSDSS']
    rows.sort(key=lambda r:(order.index(r['BandPass']) if r['BandPass'] in order else 3,r['BandPass']))
    return [(r['BandPass'],r) for r in rows],load

def optical(field,card,add):
    key=card['key'];survey='nsc' if key=='des' else key
    sky=field.sky
    # Identify the actual inputs of each matched-filter epoch by content,
    # independent of filename, download order or other visits on the same day.
    matches={}
    roots=[field.folder/('des-visits' if key=='des' else 'registered')]
    if len(card['epochs'])==1:roots=[]
    elif field.radius==25 and key!='des' and field.target.get('oid'):roots.append(s.VET/'Registered')
    for root in roots:
        folder=s.cached.target_folder(field.key,root)
        if not folder:continue
        doc=get_json(folder/(survey+'-epochs.json'))
        if not doc or len(card['epochs'])<2:continue
        for i,hashes in enumerate(doc['input_sha256']):
            for b,digest in hashes.items():
                reg=doc['registration'][i].get('registration',{}).get(b,{})
                matches[digest]=(f'Epoch {i+1}',reg)
        break
    paths=list((field.folder/'visits'/'exposures').glob(f'{field.key}-{survey}-*.fits'))
    if not paths and matches and field.target.get('oid'):
        # Avoid enumerating an optional multi-object archive in Documents.
        for phase in ('early','late'):
            for b in doc['bands']:
                p=s.VET/'Build/Survey Blinks/FITS'/f'{field.key}-{survey}-{phase}-{b}.fits'
                if p.is_file():paths.append(p)
    files={sha256(p.read_bytes()).hexdigest():p for p in paths}
    seen=set()
    def visit(digest,p):
        raw=p.read_bytes()
        if key=='des' and fits.getheader(BytesIO(raw)).get('PROPID')!='2012B-0001':return
        b=p.stem.split('-')[2]
        if b in ('early','late'):b=p.stem.split('-')[-1]
        (plane,_),mjd,_=s.blink.observe(raw,survey,b,sky)
        if survey=='nsc' and s.optical.sharp_outliers(plane):return
        group,reg=matches.get(digest,('Other visits' if matches else 'Visits',{}))
        if 'offset_arcsec' in reg:
            plane=s.optical.warp(plane,reg['scale'],np.array(reg['offset_arcsec'])/s.optical.SCALE)
        tag=(b,round(mjd,4))
        if tag in seen:return
        add(filters.band_name(key,b),iso(mjd),mono(plane),group,
            f"{card['title']} · MJD {mjd:.5f} · {reg.get('method','archive WCS')}")
        seen.add(tag)
    for digest in list(matches)+[d for d in files if d not in matches]:
        if digest not in files:continue
        try:visit(digest,files[digest])
        except (NoImage,s.optical.NoCoverage,OSError,KeyError,ValueError,StopIteration):continue
    if key not in ('ps1','des','nsc'):return
    raw_dir=field.folder/'raw'
    stacks=sorted(raw_dir.glob(f'{field.key}-{key}-*.fits'))
    if not stacks and field.radius<=25 and field.target.get('oid') and len(card['epochs'])==1:
        shared=s.VET/'Build/Registered Colors/FITS'
        stacks=[p for b in 'yzirg' if (p:=shared/f'{field.key}-{key}-{b}.fits').is_file()]
    if not stacks and not seen and key=='nsc':
        raw_dir.mkdir(exist_ok=True)
        s.optical.fetch_nsc(s.archive,field.target_tuple,sky,s.archive.Download(.25),raw_dir,all_bands=True)
        stacks=sorted(raw_dir.glob(f'{field.key}-{key}-*.fits'))
    for p in stacks:
        b=p.stem.split('-')[-1]
        try:
            raw=p.read_bytes()
            if key=='nsc':
                visit(sha256(raw).hexdigest(),p)
                continue
            plane,_=s.optical.image_fits(raw,sky,key)
            add(filters.band_name(key,b),'Coadd',mono(plane),'Deep stacks',s.NAMES[key]+' · science FITS')
        except (NoImage,s.optical.NoCoverage,OSError,KeyError,ValueError,StopIteration):continue

def unwise(field,card,add):
    library=s.registered_blink
    releases=[library.load_release(p) for p in library.fetch_bundles(field.ra,field.dec,field.unwise_side,field.folder/'unwise')]
    _,dates,_,levels,valid,stretch=library.select_tile(
        releases,field.ra,field.dec,field.unwise_side,tile_id=card.get('tile'),reference=card.get('stretch'),
        registration=card.get('registration'),native_grid=card.get('native_grid'))
    for i,planes in enumerate(levels):
        for b,plane in enumerate(planes):
            pixels=np.uint8(np.rint(255*plane))
            pixels[~valid[i]]=0
            add('W'+str(b+1),interval([iso(v) for v in dates[i]]),Image.fromarray(pixels),f'Epoch {i+1}',
                'unWISE · '+('NEO1' if not i else 'NEO11 minus NEO5')+' · native pixels',field.unwise_width,
                stretch=stretch)

def missions(field,card,add):
    key=card['key'];sky=field.sky
    def group(dt):
        for i,epoch in enumerate(card['epochs']):
            span=re.findall(r'\d{4}-\d{2}-\d{2}',epoch)
            if span and span[0]<=dt<=span[-1] and len(card['epochs'])>1:return f'Epoch {i+1}'
        return 'Other visits' if len(card['epochs'])>1 else 'Band images'
    if key in ('dss','sdss','2mass','spitzer'):
        path=field.folder/(key+'-irsa.xml')
        if not path.exists():return
        for node in ET.parse(path).iter('image'):
            url=node.findtext('fitsurl')
            if not url:continue
            path=field.folder/'irsa'/(sha256(url.encode()).hexdigest()[:20]+'.fits')
            if not path.exists():continue
            try:
                plane,h=reproject(path.read_bytes(),sky)
                dt=node.findtext('obsdate') or h.get('DATE-OBS')
                dt=dt[:10] if dt else 'Date unavailable'
                b=filters.band_name(key,node.findtext('band','').strip())
                add(b,dt,mono(plane),group(dt),'IRSA · '+card['title']+' · science FITS')
            except (NoImage,ValueError,OSError,StopIteration):continue
    elif key in ('spherex','ztf','euclid'):
        folder=field.folder/('spx' if key=='spherex' else key)
        for path in sorted(folder.glob('*.fits')):
            try:
                if key=='spherex':
                    h=fits.getheader(path,extname='IMAGE')
                    plane,lam,width=spx_plane(path.read_bytes(),field)
                    b=f"D{h['DETECTOR']} · {lam:.3f} μm"
                    dt=h['DATE-OBS'][:10]
                else:
                    plane,h=reproject(path.read_bytes(),sky)
                    if key=='ztf':
                        d=path.name.split('_')[1]
                        dt=f'{d[:4]}-{d[4:6]}-{d[6:8]}'
                        b=h['FILTER'].split('_')[-1]
                    else:
                        b=path.stem;dt='DR1 coadd'
                add(b,dt,mono(plane),group(dt),'IRSA · '+path.name)
            except (NoImage,OSError,ValueError,KeyError,StopIteration):continue

def load_details(field,card,emit):
    key=card['key'];source=card['source']
    if key == "rubin":
        # The inspector already exposes both frames. No archive mosaics match this grid.
        return [card['note']]
    sent=set();issues=[]
    def add(b,dt,im,group,provenance,width=None,stretch=None):
        seed=sha256(im.tobytes()+b.encode()).hexdigest()[:18]
        if seed in sent:return
        product=render(field,'band-'+seed,card['title'],[im],b,[dt],provenance,width=width,note=group,stretch=stretch)
        if key=='unwise' and stretch is not None:
            # Vetting blinks keep their archived TAN pixel center, which can be off-center.
            product.update(marker=card['marker'],registration=card.get('registration'))
        sent.add(seed)
        emit(product)
    def parallel(tasks,fn):
        missing=set();ok=set()
        with ThreadPoolExecutor(3) as pool:
            jobs={pool.submit(fn,r):name for name,r in tasks}
            for f in as_completed(jobs):
                try:
                    b,dt,im,info=f.result()
                    add(b,dt,im,'Band images',info)
                    ok.add(jobs[f])
                except Exception as exc:
                    print(jobs[f],type(exc).__name__,str(exc)[:120],file=sys.stderr)
                    missing.add(jobs[f])
        if missing-ok:issues.append('No usable cutout for '+', '.join(sorted(missing-ok))+'.')
    def hips(ids):
        def retrieve(pair):
            b,ident=pair
            image,fmt=one_band(field,ident)
            return b,'Mosaic',image,ident+' · '+('science FITS' if fmt=='fits' else 'single-band preview')
        parallel([(b,(b,i)) for b,i in ids.items()],retrieve)
    # Retain pass-specific HiPS and other visits even after a static card
    # has been upgraded to a native blink. One independent sequence per filter.
    rows=obs.read_rows(field,key)
    by_filter=obs.grouped(rows)
    if rows:
        def select(group):
            result=obs.comparison(field,group,max_reads=5)
            return obs.timeline(field,group,result)
        with ThreadPoolExecutor(3) as pool:
            jobs={}
            for (band,channel),group in by_filter.items():
                # Keep deep references independently accessible even when
                # a native visit pair in this filter wins the main finder.
                for deep in (False,True):
                    subset=[v for v in group if (v.kind=='coadd')==deep]
                    if subset:jobs[pool.submit(select,subset)]=band
            for future in as_completed(jobs):
                try:
                    item=future.result()
                    n=len(item['epochs'])
                    if item.get('visit_issue'):issues.append(item['visit_issue'])
                    group='Blinks' if n>1 else 'Deep stacks' if item['epochs']==['Deep stack'] else 'Visits'
                    if Path(item['path']).name==Path(card['path']).name:
                        sent.add('primary')
                        continue
                    seed=sha256((item['path']+item['bands']).encode()).hexdigest()[:18]
                    if seed not in sent:
                        emit(dict(item,key='band-'+seed,note=group))
                        sent.add(seed)
                except Exception as exc:
                    issues.append(f'{jobs[future]} · '+('No usable detector' if isinstance(exc,NoImage) else 'Archive cutout unavailable'))
    offered=layers.options(field,key)
    if offered:
        hips(offered)
    if key in ('ps1','nsc','des','ukidss','uhs') and not card.get('product_kind') and not source.startswith(('CDS/','VOXASTRO/','wfau.')):
        optical(field,card,add)
    elif key=='unwise' and not source.startswith('CDS/'):
        unwise(field,card,add)
    elif key in ('2mass','dss','sdss','spitzer','spherex','ztf','euclid') and source.startswith('IRSA'):
        missions(field,card,add)
    elif key in s.VIEWER and not card.get('product_kind'):
        layer=key
        if key=='ls-dr11' and 'i' in card['bands'].split(' / '):layer='ls-dr11-south-griz'
        try:planes=viewer_planes(field,layer)
        except Exception:
            if layer!=key:planes=viewer_planes(field,key)
            elif key=='ls-dr10':planes={}
            else:raise
        order=card['bands'].split(' / ')
        usable=[]
        for b in dict.fromkeys(order+list(planes)):
            if planes.get(b) is not None:
                add(b,'Coadd',planes[b],'Band images','Legacy Surveys viewer · '+layer+' · science FITS')
                usable.append(b)
        missing=[b for b in order if b not in usable]+[b for b,v in planes.items() if v is None and b not in order]
        if key=='ls-dr10' and missing:
            hips({b:'CDS/P/DESI-Legacy-Surveys/DR10/'+b for b in missing})
        elif missing:
            issues.append('No usable '+', '.join(missing)+' image in this cutout.')
        if usable and source.startswith('Legacy Surveys viewer') and all(b in planes for b in order):
            put_json(field.folder/'bands'/(key+'.json'),dict(source=source,usable=usable))
    elif source=='CEFCA/j-plus/J-PLUS-DR4/P':
        parallel(*jplus(field))
    if not sent and not offered:
        options=filters.ids(source)
        if not options and key in s.MOSAICS:options=filters.ids(s.MOSAICS[key][0])
        if options:hips(options)
        elif key=='uhs' and '/UHSDR1/J' in source:hips({'J':source})
    if not sent and not issues:issues.append('The archive provides only the finder shown here for this field.')
    if '/NSNS/' in source:issues.append('The archive provides a combined visual continuum image.')
    return list(dict.fromkeys(issues))
