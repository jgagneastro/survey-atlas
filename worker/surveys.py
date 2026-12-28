"""Archive and registered-cache adapters. All image coordinates are ICRS TAN."""
import csv
import layers
import hashlib
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO, StringIO
from itertools import combinations
from pathlib import Path
import re
from types import SimpleNamespace
from urllib.parse import urlsplit
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.time import Time
import cache_finder_charts as archive
import cache_finder_blinks as blink
import cache_optical_finders as optical
from mocaviz import local_optical as cached
import registered_blink
import gaia_registration as gaia
import unwise_stretch
from core import (NoImage, composites, fetch, get_json, inspect_image, interval, iso,
                  media, put_json, render, reproject, write)

NAMES={'ps1':'Pan-STARRS DR2','nsc':'NSC DR2','des':'DES DR2','uhs':'UHS','ukidss':'UKIDSS',
       'unwise':'unWISE','dss':'Digitized Sky Survey','2mass':'2MASS','sdss':'SDSS',
       'spitzer':'Spitzer SEIP','spherex':'SPHEREx','euclid':'Euclid DR1','ztf':'ZTF','vhs':'VHS'}
VET=Path.home()/'Documents/Vetting/Finder Charts'
MOSAICS={
 'ps1':('CDS/P/PanSTARRS/DR1/color-i-r-g','i / r / g','Deep stack'),
 'des':('CDS/P/DES-DR2/ColorIRG','i / r / g','2013–2019 coadd'),
 'ukidss':('VOXASTRO/P/UKIDSS/JHK/color','K / H / J','Survey mosaic · 2005–2012'),
 'uhs':('wfau.roe.ac.uk/P/UHSDR1/J','J','DR1 mosaic · 2012–2015'),
 'vhs':('VOXASTRO/P/VHS/JKs/color','J / Ks','Survey mosaic'),
 '2mass':('CDS/P/2MASS/color','Ks / H / J','Survey mosaic · 1997–2001'),
 'sdss':('CDS/P/SDSS9/color','i / r / g','DR9 mosaic'),
 'spherex':('CDS/P/SPHEREx/QR2/color','D1 / D2 / D3 / D4 / D5 / D6','QR2 mosaic'),
 'ztf':('CDS/P/ZTF/DR7/color','g / r / i','DR7 mosaic'),
 'unwise':('CDS/P/unWISE/color-W2-W1W2-W1','W2 / W1','Full-depth coadd')}

def hips(field,key,identifier,bands,epoch,title=None):
    params=dict(hips=identifier,ra=field.ra,dec=field.dec,width=200,height=200,fov=field.width/3600,
                coordsys='icrs',projection='TAN',rotation_angle=0,format='png')
    last=None
    for host in ['alasky','alaskybis']:
        try:
            raw=fetch(f'https://{host}.cds.unistra.fr/hips-image-services/hips2fits',params,timeout=24)
            with Image.open(BytesIO(raw)) as im: image=inspect_image(im)
            return render(field,key,title or NAMES.get(key,key),[image],bands,[epoch],identifier)
        except NoImage: raise
        except Exception as e: last=e
    raise last

def registry(field):
    params=dict(RA=field.ra,DEC=field.dec,SR=field.radius/3600,get='record',fmt='json',
                expr='dataproduct_type=image && hips_service_url=*',
                fields='ID,obs_title,obs_collection,hips_pixel_scale,hips_order,hips_tile_width,t_min,t_max,dataproduct_subtype')
    results=json.loads(fetch('https://alasky.cds.unistra.fr/MocServer/query',params,timeout=30))
    groups={}
    for row in results:
        if 'color' not in row.get('dataproduct_subtype','').split():continue
        ident=row['ID']
        # A small finder needs resolved image samples. Exclude catalogue density
        # maps, drawings, alternate releases of the same survey and simulations.
        if layers.scale_arcsec(row)>8 or re.search(r'CONSTELLATIONS|/DM/|/GAIA/|simulat|/Drawing/|/Painting/',ident,re.I): continue
        if re.search(r'2MASS|PanSTARRS|DES[-/]|/SDSS|UKIDSS|/VHS/|/SPHEREx/|/ZTF/|unWISE|NEOWISER|DSS2',ident,re.I): continue
        group=ident
        if 'Legacy-Surveys' in ident or '/DECaLS/' in ident or 'DECaPS' in ident or '/HSC/' in ident: continue
        elif 'GALEX' in ident: group='galex'
        elif 'allWISE' in ident: group='allwise'
        elif '/NSNS/' in ident: group='nsns'
        key=layers.COLOURS.get(ident,'hips-'+hashlib.sha256(group.encode()).hexdigest()[:12])
        # Use the most recent release for duplicate footprint hits.
        rank=tuple(int(v) for v in re.findall(r'\d+',ident))
        if key in groups and groups[key][0] >=rank: continue
        title={'galex':'GALEX','allwise':'AllWISE','nsns':'NSNS narrowband'}.get(group,row.get('obs_title',ident))
        if 'HERSCHEL/SPIRE' in ident:title='Herschel SPIRE'
        if 'J-PLUS' in ident:title='J-PLUS DR4'
        if '/MAMA/' in ident:title='MAMA photographic'
        end=row.get('t_max'); start=row.get('t_min')
        try: epoch=interval([iso(start),iso(end)])+' · survey span' if start and end else 'Mosaic · date unavailable'
        except (ValueError,OverflowError): epoch='Mosaic · date unavailable'
        groups[key]=(rank,(key,title,ident,epoch))
    return dict(colours=[entry for rank,entry in groups.values()],bands=layers.select(results))

def registered(field,key,roots):
    for root in roots:
        folder=cached.target_folder(field.key,root)
        if not folder or not folder.is_dir(): continue
        record=cached.blink_manifest(field.key,root,field.width).get(key)
        if record:
            try:
                return media(field,key,NAMES[key],' / '.join(record['bands']),record['epochs'],
                             'Registered science exposures',(folder/(record['product']+'.gif')).read_bytes(),
                             center=[record['ra'],record['dec']])
            except NoImage: pass
    for root in roots:
        doc=cached.manifest(field.key,root)
        if not doc or doc.get("field_arcsec",50)!=field.width: continue
        row=doc['charts'].get(key) or doc['alternates'].get(key)
        if not row: continue
        dates=[]
        if key=='nsc' and root==field.folder/'registered':
            for b in row['bands']:
                p=field.folder/'raw'/f'{field.key}-nsc-{b}.fits'
                if p.is_file(): dates.append(fits.getheader(p).get('DATE-OBS'))
        epoch=interval(dates) if any(dates) else {'ps1':'Deep stack · 2010–2014','des':'Coadd · 2013–2019','nsc':'Exposure dates unavailable'}.get(key,'Survey mosaic')
        try:
            return media(field,key,NAMES[key],' / '.join(row['bands']),[epoch],'Registered science FITS',
                         (cached.target_folder(field.key,root)/(row['product']+'.png')).read_bytes(),
                         center=[doc['ra'],doc['dec']])
        except NoImage: continue
    return None

def local_still(field,key):
    if field.radius!=25:return None
    choices={'2mass':[('2mass-color','Ks / H / J','Survey mosaic · 1997–2001')],
             'ps1':[('ps1-irg','i / r / g','Deep stack · 2010–2014')],
             'des':[('des-yzi','Y / z / i','Coadd · 2013–2019')],
             'nsc':[('nsc-izy','i / z / Y','Exposure dates unavailable'),('nsc-dr2','Single band','Exposure date unavailable')]}
    if not field.target['oid'] or key not in choices:return None
    base=VET/'Charts'/f'{int(field.key)%1000:03}'
    d=get_json(base/f'{field.key}-{key}.json')
    if not d or d.get('fov_arcsec')!=50:return None
    for slug,bands,epoch in choices[key]:
        if d['results'].get(slug,{}).get('status')!='ready':continue
        path=base/f'{field.key}-{slug}.png'
        if path.is_file():
            try: return media(field,key,NAMES[key],bands,[epoch],'Vetting finder cache',path.read_bytes(),center=(d['ra'],d['dec']))
            except NoImage: continue

UNWISE_NOTE = 'Shared W1/W2 stretch · center-weighted + zscale · 2.75″ pixels'

def unwise_note(reg):
    label = f"Gaia DR3 · {reg['reference_count']} references" if reg else "Archive WCS · no Gaia alignment"
    return f"{label} · {UNWISE_NOTE}"

def unwise(field):
    paths=registered_blink.fetch_bundles(field.ra,field.dec,field.unwise_side,field.folder/'unwise')
    data,doc=registered_blink.render([registered_blink.load_release(p) for p in paths],field.ra,field.dec,field.unwise_side,
                                     cache=field.folder.parent/gaia.VERSION,allow_native=True)
    card=media(field,'unwise','unWISE','W1 / W2',doc['dates'],'NEO1 and NEO11 minus NEO5',data,width=field.unwise_width,
               note=unwise_note(doc['registration']),stretch=doc['stretch'])
    return dict(card,tile=doc['tile'],registration=doc['registration'])

def static_optical(field):
    raw=field.folder/'raw'
    raw.mkdir(exist_ok=True)
    sky=field.sky
    client=archive.Download(.25)
    inputs,errors=optical.fetch_inputs(archive,field.target_tuple,raw,sky,client,all_bands=True)
    nsc,issues=optical.fetch_nsc(archive,field.target_tuple,sky,client,raw,all_bands=True)
    if nsc: inputs['nsc']=nsc
    registered_planes=optical.register_fields(field.target_tuple,inputs,{})
    products=optical.vetting_charts(registered_planes)
    folder=cached.target_folder(field.key,field.folder/'registered')
    optical.save_vetting_charts(folder,field.target_tuple,products,{**errors,**issues},archive)
    # Preserve real single- and two-band fields when no calibrated triplet exists.
    frames,meta=optical.render_fields(*registered_planes,band_ratios=True)
    results=[]
    for k,frame in frames.items():
        item=registered(field,k,[field.folder/'registered'])
        if not item:
            item=render(field,k,NAMES[k],[frame],' / '.join(meta[k]['bands']),['Date unavailable'],'Registered science FITS')
        results.append(item)
    for k in ('ps1','des'):
        if k not in frames and not (k=='ps1' and field.dec < -31.5):
            try: results.append(hips(field,k,*MOSAICS[k]))
            except Exception: pass
    if not results and (errors or issues):
        raise RuntimeError('Optical archive queries did not return usable cutouts')
    return results

def candidates(field,key,des=False):
    client=archive.Download(.25)
    raw=field.folder/'visits'
    raw.mkdir(exist_ok=True)
    index=raw/(key+'-rows.json')
    rows=get_json(index)
    if rows is None:
        rows=blink.exposures(key,field.target_tuple,client)
        put_json(index,rows)
    if not rows: raise NoImage('No indexed exposures')
    sky=field.sky
    refs,_=optical.fetch_inputs(archive,field.target_tuple,field.folder/'raw',sky,None,all_bands=True)
    # A bad exposure in a top-ranked triplet should not exclude the other
    # visits in an entire survey. Cache failures per exposure for this search.
    invalid=set()
    triples=('zrg','zig','irg','yzi') if des else ('yzi','zrg','zig','irg','zir')
    for rgb in (*triples, *'yzirg'):
        tries=0
        for early,late in blink.pairs(rows,rgb,1):
            if tries>=12: break
            groups=[early,late]
            ids=[r.get('filename') or r.get('exposure') for v in groups for r in v]
            if invalid.intersection(ids): continue
            tries+=1
            visits=[]
            try:
                for group in groups:
                    bands={}
                    for row in group:
                        try: bands.update(blink.download_visit(key,field.target_tuple,[row],raw,client))
                        except (optical.NoCoverage,archive.NoCoverage,ValueError,StopIteration,OSError):
                            invalid.add(row.get('filename') or row.get('exposure'))
                            raise
                    visits.append(bands)
                root=field.folder/('des-visits' if des else 'registered')
                if des and not all(str(fits.getheader(BytesIO(v)).get('PROPID',''))=='2012B-0001' for group in visits for v in group.values()):
                    continue
                motion=(field.target.get('pmra') or 0,field.target.get('pmdec') or 0,field.target.get('epoch'))
                doc=blink.build(field.target_tuple,key,rgb,visits,refs,root,min_gap=1,motion=motion)
            except (optical.NoCoverage,archive.NoCoverage,ValueError,StopIteration,OSError):continue
            gif=cached.target_folder(field.key,root)/(doc['product']+'.gif')
            epochs=[interval([iso(a),iso(b)]) for a,b in doc['mjds']]
            result=media(field,key,NAMES[key],' / '.join(rgb),epochs,'Registered, independently dated science exposures',gif.read_bytes())
            if des:
                return [{**result,'key':'des','title':'DES','source':'DES exposures · NSC DR2 processing','note':'DES program 2012B-0001'}]
            return [result]
    raise NoImage('No usable matched-filter epoch pair')

def local_ir(field,key):
    args=SimpleNamespace(raw=VET/'Build/Survey Blinks/FITS',output=field.folder/'registered',
                         reference=field.folder/'raw',refresh=False,min_gap_days=1.)
    if field.target['oid'] and blink.run(field.target_tuple,key,args,None,(0,0,None)):
        result=registered(field,key,[args.output])
        if result:return result
    raise NoImage('No registered local visits')

def irsa(field,key):
    survey={'2mass':'2MASS','dss':'DSS','sdss':'SDSS','spitzer':'SEIP'}[key]
    file=field.folder/(key+'-irsa.xml')
    if file.is_file():raw=file.read_bytes()
    else:
        raw=fetch('https://irsa.ipac.caltech.edu/applications/finderchart/servlet/api',
                  dict(locstr=f'{field.ra} {field.dec}',subsetsize=max(.5,field.width*1.2/60),survey=survey),timeout=30,attempts=1)
    root=ET.fromstring(raw)
    if root.get('status')!='ok':raise RuntimeError(root.findtext('message') or 'IRSA unavailable')
    write(file,raw)
    rows=[(n.findtext('band') or '',n.findtext('obsdate'),n.findtext('fitsurl'))
          for n in root.iter('image') if n.findtext('fitsurl')]
    if not rows:raise NoImage('No indexed images')
    def load(row):
        band,dt,url=row
        if urlsplit(url).hostname!='irsa.ipac.caltech.edu':raise ValueError('Unexpected IRSA location')
        cache=field.folder/'irsa'/(hashlib.sha256(url.encode()).hexdigest()[:20]+'.fits')
        raw=cache.read_bytes() if cache.is_file() else fetch(url,timeout=24,attempts=1)
        plane,h=reproject(raw,field.sky)
        if not cache.exists(): write(cache,raw)
        return band,(dt or h.get('DATE-OBS')),plane
    data={}
    errors=[]
    with ThreadPoolExecutor(3) as pool:
        jobs=[pool.submit(load,r) for r in rows]
        for job in jobs:
            try:
                band,dt,plane=job.result();data[band]=(dt,plane)
            except Exception as e: errors.append(str(e))
    if not data: raise RuntimeError(errors[0] if errors else 'No cutouts')
    if key=='dss':
        bands=[b for b in ('Red','Blue') if all(f'DSS{i} {b}' in data for i in (1,2))]
        if bands:
            groups=[[data[f'DSS{i} {b}'] for b in bands] for i in (1,2)]
            if all(dt for g in groups for dt,_ in g) and max(dt for dt,_ in groups[0])<min(dt for dt,_ in groups[1]):
                return render(field,key,NAMES[key],composites([[im for _,im in g] for g in groups]),
                              ' / '.join(bands)+' plates',[interval([dt for dt,_ in g]) for g in groups],'IRSA · DSS1 and DSS2')
        keys=sorted(data,key=lambda b: ('DSS2' not in b,{'IR':0,'Red':1,'Blue':2}.get(b.split()[-1],3)))
        keys=[k for k in keys if k.split()[0]==keys[0].split()[0]][:3]
    else:
        order={'2mass':['K','H','J'],'sdss':['i','r','g','z','u'],'spitzer':['IRAC4','IRAC2','IRAC1']}[key]
        keys=sorted(data,key=lambda k:next((i for i,b in enumerate(order) if k.lower().split()[-1].startswith(b.lower())),30))[:3]
    bands=' / '.join(keys)
    return render(field,key,NAMES[key],composites([[data[k][1] for k in keys]]),bands,
                  [interval([data[k][0] for k in keys])],'IRSA Finder Chart · science FITS')

def cached_unwise(field):
    if field.radius!=25:return None
    if not field.target['oid']:return None
    base=Path.home()/'Documents/Vetting/unWISE/GIFs'
    d=get_json(base/(field.key+'.json'))
    if not d or d.get('profile')!='unwise-neo1-neo5-neo11-50as-v1':return None
    try:
        reg=d.get('registration')
        if not gaia.valid(reg,d.get('tile'),d['mjds']):return None
        stretch=d.get('stretch')
        if (not isinstance(stretch,dict) or stretch.get('renderer')!=unwise_stretch.RENDERER
                or stretch.get('mode')!=unwise_stretch.MODE):
            return None
        data=(base/(field.key+'.gif')).read_bytes()
        if hashlib.sha256(data).hexdigest()!=d.get('gif_sha256'):return None
        w=d['wcs']
        if w['NAXIS1']!=19 or w['NAXIS2']!=19:return None
        dx,dy=optical.position_offset(field.ra,field.dec,w['CRVAL1'],w['CRVAL2'])
        x=(w['CRPIX1']-.5+dx/2.75)/w['NAXIS1']
        y=(w['NAXIS2']-w['CRPIX2']+.5+dy/2.75)/w['NAXIS2']
        if not (.08<x<.92 and .08<y<.92):return None
        epochs=[interval([iso(a),iso(b)]) for a,b in d['mjds']]
        card=media(field,'unwise','unWISE','W1 / W2',epochs,'NEO1 and NEO11 minus NEO5',
                   data,width=w['NAXIS1']*2.75,point=[x,y],note=unwise_note(reg),stretch=stretch)
        return dict(card,tile=d['tile'],registration=reg,native_grid=w)
    except (KeyError,TypeError,ValueError,OSError,NoImage):return None

# The viewer has its own image layers, including surveys absent from the
# color HiPS list. DR10 and DR11 contain overlapping data, so each is a still.
VIEWER={
    'ls-dr10': ('Legacy Surveys DR10','z / i / r / g','CDS/P/DESI-Legacy-Surveys/DR10/color'),
    'ls-dr11': ('Legacy Surveys DR11','z / r / g','CDS/P/DESI-Legacy-Surveys/DR11/color'),
    'decaps2': ('DECaPS DR2','z / r / g',None),
    'hsc-dr3': ('HSC DR3','z / r / g',None),
    'vlass1.2': ('VLASS 1.2','2–4 GHz',None),
}

def viewer(field,key):
    title,bands,alternative=VIEWER[key]
    params=dict(layer=key,ra=field.ra,dec=field.dec,size=200,pixscale=field.width/200)
    endpoint='https://legacysurvey.org/viewer/jpeg-cutout'
    try:
        raw=fetch(endpoint,params,timeout=20)
        with Image.open(BytesIO(raw)) as im:
            if im.size!=(200,200):raise NoImage('Unexpected cutout dimensions')
            inspect_image(im)
        return media(field,key,title,bands,['Coadd · field date unavailable'],f'Legacy Surveys viewer · {key}',raw)
    except Exception:
        if not alternative:raise
        return hips(field,key,alternative,bands,'Coadd · field date unavailable',title)
