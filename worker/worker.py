"""One read-only target lookup per process. Newline-delimited events feed AppKit."""
import argparse
import re
import shutil
import display_scale
import unwise_stretch
import gaia_registration as gaia
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from functools import partial
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import warnings
import certifi

# urllib-based archive clients and requests use the same bundled trust store.
os.environ.setdefault('SSL_CERT_FILE',certifi.where())
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
protocol=sys.stdout
sys.stdout=sys.stderr

from astropy import log as astro_log
astro_log.setLevel('ERROR')
from core import Field, NoImage, get_json, put_json, adjusted
from rubin import rubin_card
from missions import euclid, spherex, ztf
from resolver import resolve
import surveys as s
import filters
import archives
import layers
import observations as obs
from details import load_details

def event(kind,**data):
    print(json.dumps(dict(type=kind,**data),ensure_ascii=False,allow_nan=False),file=protocol,flush=True)

def friendly(error):
    if isinstance(error,NoImage): return str(error)
    if getattr(error,'response',None) is not None: return f'Archive returned HTTP {error.response.status_code}'
    if isinstance(error,TimeoutError) or 'timed out' in str(error).lower():return 'Archive timed out'
    return str(error).split(' for url:')[0].split(' (Caused by')[0][:160]

def preference(card):
    """Choose deterministically as independent providers finish in any order."""
    animated = len(card['epochs']) > 1
    kind = card.get('product_kind')
    if animated:
        # Keep registered local and matched multiband products when available.
        return (2, kind != 'visits', card.get('baseline', 0))
    if card['bands']=='Filters undocumented':return (1, 0, 0)
    return (1, 3 if ' / ' in card['bands'] else 2 if kind == 'visits' else 1, 0)


def view(field, refresh, extended=False):
    state_file=field.folder/'gallery.json'
    state=get_json(state_file) or {}
    if state.get('radius',25)!=field.radius:state={}
    previous={}
    for item in state.get('cards',{}).values():
        key=layers.COLOURS.get(item['source'], item['key'])
        migrated=dict(item,key=key)
        if key not in previous or preference(migrated)>preference(previous[key]):
            previous[key]=migrated
    retry_registration=False
    cards={}
    checks={k:v for k,v in state.get('checks',{}).items()
            if k not in ('ps1-visits','nsc-visits','des-visits','ztf-visits','spherex-visits','euclid')}
    now=time.time()
    def save():
        put_json(state_file,dict(target=field.target,radius=field.radius,cards={k:{**v,'path':Path(v['path']).name} for k,v in cards.items()},checks=checks))
    def publish(card):
        if not card:return
        card=filters.annotate(field,card)
        key=card['key'];old=cards.get(key)
        if key in layers.GROUPS and card['source'] in layers.COLOURS:
            card=dict(card,title=layers.GROUPS[key][0])
        if old and (old==card or preference(old)>preference(card)):return
        cards[key]=card
        if key not in previous or previous[key]['path']!=Path(card['path']).name:
            # A click can arrive before the gallery's other requests finish.
            put_json(state_file,dict(target=field.target,radius=field.radius,cards={**previous,**{k:{**v,'path':Path(v['path']).name} for k,v in cards.items()}},checks=checks))
        event('card',card=card)
    # Revalidate against the local review queue on every lookup, including cache hits.
    previous.pop("rubin", None)
    try:
        publish(rubin_card(field))
    except (OSError, ValueError, NoImage):
        pass
    for key,item in previous.items():
        blink=key=='unwise' and len(item['epochs'])==2
        if blink and item.get('scaling')!=unwise_stretch.SCALING:
            # Legacy RGB pixels cannot recover the relative W1/W2 gains.
            checks.pop('unwise',None)
            continue
        if blink and not gaia.valid(item.get('registration'),item.get('tile')):
            checks.pop('unwise',None)
            if item.get('registration') is not None:
                continue
            # Keep a usable archive-WCS card visible while requesting a Gaia tie.
            item=dict(item,note=s.unwise_note(None))
            retry_registration=True
        path=field.folder/'media'/Path(item['path']).name
        if path.is_file():
            try:
                from PIL import Image
                with Image.open(path) as im:
                    if getattr(im,'n_frames',1)!=len(item['epochs']):continue
                    for i in range(getattr(im,'n_frames',1)):im.seek(i);im.load()
                if key!='unwise' and item.get('fov')!=field.width:continue
                if key=='unwise' and item.get('fov') not in (field.unwise_width,field.width):continue
                current={**item,'path':str(path)}
                if not blink and item.get('scaling')!=display_scale.VERSION:
                    current=adjusted(field,current,path.read_bytes())
                publish(current)
            except (OSError,ValueError):pass
    roots=[field.folder/'registered']
    if field.radius==25 and field.target['oid']:roots.append(s.VET/'Registered')
    for key in ['ps1','nsc','des','ukidss','uhs','2mass']:
        if key in cards:continue
        try:publish(s.registered(field,key,roots) or s.local_still(field,key))
        except (ValueError,OSError,KeyError,NoImage):pass
    if retry_registration or 'unwise' not in cards or len(cards['unwise']['epochs'])<2:
        cached=s.cached_unwise(field)
        if cached:
            publish(cached)
            retry_registration=False
    # Job keys refer to independent archive operations, including attempts to
    # upgrade an existing still. Reopening a target can immediately replay it.
    jobs={}
    def queue(id,label,fn,keys=(),ttl=86400*7):
        last=checks.get(id,{})
        age=now-last.get('at',0)
        fresh=age<(ttl if last.get('status') in ('ok','empty') else 600)
        if not refresh and fresh and (last.get('status')!='ok' or all(k in cards for k in last.get('keys',keys))):return
        jobs[id]=(label,fn)
    def attempt(fn,fallback):
        try:return fn()
        except Exception as first:
            try:return fallback()
            except Exception as second:
                if isinstance(first,NoImage):raise second
                raise first
    def mosaic(key):
        return s.hips(field,key,*s.MOSAICS[key])
    # Start footprint discovery before slower RGB and time-series jobs.
    regfile=field.folder/'footprints-v2.json'
    def discover():
        if not refresh and regfile.is_file() and now-regfile.stat().st_mtime<86400*7:
            doc=get_json(regfile)
            if doc is not None:return doc
        doc=s.registry(field)
        put_json(regfile,doc)
        return doc
    jobs['registry']=('Survey footprints',discover)
    for key,(title,_,_) in s.VIEWER.items():
        queue(key,title,partial(s.viewer,field,key),(key,))
    for k in ('2mass','dss','sdss','spitzer'):
        fn=partial(s.irsa,field,k)
        if k in s.MOSAICS:fn=partial(attempt,fn,partial(mosaic,k))
        queue(k,s.NAMES[k],fn,(k,))
    if refresh or not all(k in cards for k in ('ps1','nsc','des')):
        queue('optical','Registered optical stills',partial(s.static_optical,field))
    for k in ('ps1','nsc'):
        if refresh or k not in cards or len(cards[k]['epochs'])<2:
            queue(k+'-visits-v2',s.NAMES[k]+' visits',partial(s.candidates,field,k))
    if 'nsc' in cards and len(cards['nsc']['epochs'])==2 and (refresh or 'des' not in cards or len(cards['des']['epochs'])<2):
        queue('des-visits-v2','DES visits',partial(s.candidates,field,'nsc',des=True))
    for k in ('uhs','ukidss'):
        if refresh or k not in cards or len(cards[k]['epochs'])<2:
            queue(k,s.NAMES[k],partial(attempt,partial(s.local_ir,field,k),partial(mosaic,k)))
    queue('vhs','VHS',partial(mosaic,'vhs'))
    if retry_registration or 'unwise' not in cards or len(cards['unwise']['epochs'])<2:
        queue('unwise','unWISE',partial(attempt,partial(s.unwise,field),partial(mosaic,'unwise')))
    for key,fn in [('spherex',spherex),('ztf',ztf)]:
        # Retrieve a survey mosaic independently of the epoch archive.
        if key not in cards:queue(key+'-mosaic',s.NAMES[key]+' mosaic',partial(mosaic,key))
        if refresh or key not in cards or len(cards[key]['epochs'])<2:queue(key+'-visits-v2',s.NAMES[key]+' visits',partial(fn,field))
    queue('euclid-v2','Euclid DR1',partial(euclid,field))
    with (ThreadPoolExecutor(6) as pool, ThreadPoolExecutor(4) as indexes,
          ThreadPoolExecutor(3) as images):
        pending={pool.submit(fn): (k,title) for k,(title,fn) in jobs.items()}
        for name,label,search in archives.searches(field, extended):
            op='index-'+name
            last=checks.get(op,{})
            if not refresh and last.get('status')=='failed' and now-last.get('at',0)<600:
                continue
            pending[indexes.submit(obs.index,field,name,search,refresh)]=(op,label)
        while pending:
            event('progress',pending=len(pending))
            ready,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in ready:
                k,title=pending.pop(future)
                try:
                    result=future.result()
                    if k=='registry':
                        jobs.clear()
                        for key,name,ident,epoch in result['colours']:
                            queue('color-'+key,name,partial(s.hips,field,key,ident,filters.label(ident),epoch,name),(key,))
                        for key,options in result['bands'].items():
                            title_=layers.GROUPS[key][0]
                            queue('bands-'+key,title_,partial(layers.preview,field,key,options),(key,))
                        pending.update({pool.submit(fn):(key,label) for key,(label,fn) in jobs.items()})
                        items=[]
                    elif k.startswith('index-'):
                        # Index files hold public observation identities. A later
                        # service may add the missing second visit for this band.
                        jobs.clear()
                        for key in result:
                            rows=obs.read_rows(field,key)
                            if not rows:continue
                            if key in cards and not obs.pairs(rows):
                                continue
                            label=rows[0].title+' visits'
                            queue('native-'+k[6:]+'-'+key,label,partial(obs.comparison,field,rows),(key,))
                        pending.update({images.submit(fn):(key,label) for key,(label,fn) in jobs.items()})
                        items=[]
                    else:items=result if isinstance(result,list) else [result]
                    for item in items:publish(item)
                    if k=='nsc-visits-v2' and items and 'des-visits-v2' not in [v[0] for v in pending.values()] and ('des' not in cards or len(cards['des']['epochs'])<2):
                        pending[pool.submit(s.candidates,field,'nsc',des=True)]=('des-visits-v2','DES visits')
                    checks[k]=dict(status='ok',at=time.time(),keys=[i['key'] for i in items],title=title)
                    issue=next((i['visit_issue'] for i in items if i.get('visit_issue')),None)
                    if issue:checks[k].update(status='partial',reason=issue)
                except Exception as error:
                    checks[k]=dict(status='empty' if isinstance(error,NoImage) else 'failed',at=time.time(),title=title,reason=friendly(error))
                    print(k,type(error).__name__,friendly(error),file=sys.stderr,flush=True)
                save()
    save()
    issues=sorted({c['title']+' · '+('Service failure · ' if c['status']=='failed' else '')+c['reason']
                   for c in checks.values() if c.get('reason')})
    event('done',issues=issues)

def seed_inputs(base,field):
    """Reuse input pixels, never rendered cards, when their sky footprint suffices."""
    if field.radius==25 or not base.is_dir():return
    files=['ztf.csv','visits/ps1-rows.json','visits/nsc-rows.json']
    if field.radius<25:
        # These images carry WCS and are sampled again on the new TAN grid.
        for d in ('raw','visits/exposures','ztf','spx','irsa','euclid','bands'):
            files.extend(str(p.relative_to(base)) for p in (base/d).glob('*.fits'))
        files.extend(p.name for p in base.glob('*-irsa.xml'))
        files.extend(['spx.xml','euclid.xml','bands/jplus.xml'])
    for rel in files:
        src=base/rel
        out=field.folder/rel
        if src.is_file() and not out.exists():
            out.parent.mkdir(parents=True,exist_ok=True)
            try:os.link(src,out)
            except OSError:shutil.copy2(src,out)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('query')
    parser.add_argument('--extended',action='store_true')
    parser.add_argument('--refresh',action='store_true')
    parser.add_argument('--resolve-only',action='store_true')
    parser.add_argument('--cache',type=Path,default=Path.home()/'Library/Caches/ca.mocadb.SurveyAtlas')
    parser.add_argument('--detail',metavar='SURVEY')
    parser.add_argument('--radius',type=int,default=25)
    args=parser.parse_args()
    if not 5<=args.radius<=120:raise ValueError('Choose a radius from 5 to 120 arcseconds.')
    if args.detail:
        if not re.fullmatch(r'(?:sky|[0-9]+)-[0-9a-f]{16}(?:-r[0-9]{1,3})?',args.query):raise ValueError('Invalid field')
        folder=args.cache/args.query
        doc=get_json(folder/'gallery.json')
        if not doc or args.detail not in doc['cards']:raise NoImage('Finder changed. Reopen the survey.')
        field=Field(doc['target'],folder,doc.get('radius',25))
        card=filters.annotate(field,doc['cards'][args.detail])
        issues=load_details(field,card,lambda item:event('card',card=item))
        revised=filters.annotate(field,card)
        if revised['bands']!=card['bands']:event('bands',message=revised['bands'])
        event('done',issues=issues)
        return
    target=resolve(args.query)
    event('target',target=target)
    if args.resolve_only:return
    signature=hashlib.sha256(f"{target['ra']:.10f},{target['dec']:.10f}".encode()).hexdigest()[:16]
    base=args.cache/(str(target['oid'] or 'sky')+'-'+signature)
    folder=base if args.radius==25 else base.with_name(base.name+f'-r{args.radius}')
    folder.mkdir(mode=0o700,parents=True,exist_ok=True)
    with (folder/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        field=Field(target,folder,args.radius)
        if not (folder/"gallery.json").is_file():seed_inputs(base,field)
        view(field,args.refresh,args.extended)

if __name__=='__main__':
    warnings.filterwarnings('ignore')
    try:main()
    except Exception as exc:
        event('error',message=friendly(exc))
        sys.exit(1)
