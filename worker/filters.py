"""Filter identities come from the specific release's HiPS properties,
Legacy viewer layer or calibrated exposure list. Do not infer from JPEG RGB.
"""
import re
from core import get_json

# Listed reddest first for optical RGB. Some bases have additional
# single-filter products beyond the bands used to generate their composite.
RECIPES = {
 'CDS/P/MAMA/ColorEJ': ('POSS-E / SRC-J', {'POSS-E':'posse','SRC-J':'srcj'}),
 'CDS/P/allWISE/color': ('W4 / W2 / W1','W4 W2 W1 W3'),
 'CDS/P/GALEXGR6_7/color': ('NUV / FUV','NUV FUV'),
 'CDS/P/GALEXGR6/AIS/color': ('NUV / FUV','NUV FUV'),
 'CDS/P/MSX/color': ('E / D / A','E D A C'),
 'CDS/P/SDSS9/color': ('i / r / g','i r g z u'),
 'CDS/P/ZTF/DR7/color': ('i / r / g','i r g'),
 'CDS/P/2MASS/color': ('Ks / H / J', {'Ks':'K','H':'H','J':'J'}),
 'CDS/P/Skymapper/DR4/color': ('i / r / g','i r g'),
 'CDS/P/PanSTARRS/DR1/color-i-r-g': ('i / r / g','i r g z y'),
 'CDS/P/DES-DR2/ColorIRG': ('i / r / g','i r g z Y'),
 'CDS/P/SPHEREx/QR2/color': ('D1 / D2 / D3 / D4 / D5 / D6','D1 D2 D3 D4 D5 D6'),
 'CDS/P/unWISE/color-W2-W1W2-W1': ('W2 / W1','W2 W1'),
 'ESAVO/P/HERSCHEL/SPIRE_RGBnorm': ('500 / 350 / 250 μm',{f'{b} μm':f'SPIRE{b}norm' for b in (500,350,250)}),
 'ESAVO/P/HERSCHEL/PACS-color': ('160 / 70 μm',{f'{b} μm':f'PACS{b}' for b in (160,70,100)}),
 'ESAVO/P/HERSCHEL/PACS_RGB_norm': ('160 / 70 μm',{f'{b} μm':f'PACS{b}norm' for b in (160,100,70)}),
 'ESAVO/P/Spitzer/IRAC134-RGB-bright': ('IRAC 4 / 3 / 1',{f'IRAC {b}':f'IRAC{b}-bright' for b in (4,3,1,2)}),
 'erosita/dr1/rate/rgb': ('0.2–0.5 / 0.5–1 / 1–2 keV',{'0.2–0.5 keV':'025','0.5–1 keV':'026','1–2 keV':'027'}),
 'CDS/P/VISIONS/DR2/color': ('Ks / H / J','Ks H J'),
 'CDS/P/Euclid/Q1/color': ('H / Y / VIS',{'H':'NISP.H','Y':'NISP.Y','VIS':'VIS','J':'NISP.J'}),
 'CDS/P/Euclid/ERO/color': ('H / Y / VIS',{'H':'NISP.H','Y':'NISP.Y','VIS':'VIS','J':'NISP.J'}),
}
LABELS = {
 'CDS/P/VPHAS/DR4/color':'i / r / Hα / g / u',
 'CDS/P/MATLAS/color':'i / r / g',
 'CDS/P/GALACTICNUCLEUS/DR1/color':'Ks / H / J',
 'CDS/P/EROS/color':'red / blue',
 'CEFCA/j-plus/J-PLUS-DR4/P':'iSDSS / rSDSS / gSDSS',
 'CDS/P/Skymapper-color-IRG':'i / r / g',
 'CDS/P/ULTRAVISTA/color/KsJY':'Ks / J / Y',
 'CDS/P/VISTA/VVV/DR4/ColorJYZ':'J / Y / Z',
 'CDS/P/THOR/continuum/color':'1060 / 1690 / 1950 MHz',
 'IPAC/P/GLIMPSE360':'IRAC 2 / 1',
 'SNU/P/KS4/DR1/colorBVI':'I / V / B',
 'CDS/P/ACES/color-SO32_SiO21_HNCO_HC3N_CS21':'SO / SiO / HNCO / HC₃N / CS',
}
for version in ('DR0_1','DR0_2'):
    RECIPES['simg.de/P/NSNS/'+version+'/hbr8']=('Hα / blue cont. / red cont.',{'Hα':'halpha','Visual cont.':'vc'})
    RECIPES['simg.de/P/NSNS/'+version+'/ohs8']=('[O III] / Hα / [S II]',{'[O III]':'oiii','Hα':'halpha','[S II]':'sii'})

def ids(source):
    if source in RECIPES:
        suffixes=RECIPES[source][1]
        if isinstance(suffixes,str):suffixes={b:b for b in suffixes.split()}
        base=source.rsplit('/',1)[0]+'/'
        return {k:base+v for k,v in suffixes.items()}
    if '/CFHTLS/' in source and source.endswith('/ugi'):
        return {b:source.rsplit('/',2)[0]+'/'+b for b in 'igurz'}
    if source=='VOXASTRO/P/VHS/JKs/color':
        return {b:'wfau.roe.ac.uk/P/VISTA/VHS/'+b[0] for b in ('Ks','J','H','Y')}
    if source=='CDS/P/Skymapper-color-IRG':
        return {b:'CDS/P/skymapper-'+b.upper() for b in 'irgzuv'}
    return {}

def label(source):
    if source in RECIPES:return RECIPES[source][0]
    if source in LABELS:return LABELS[source]
    if re.search('KiD[SZ]/DR5/color-gri$',source):return 'i / r / g'
    if re.search('KiD[SZ]/DR5/color-ug$',source):return 'g / u'
    if '/CFHTLS/' in source and source.endswith('/ugi'):return 'i / g / u'
    return 'Filters undocumented'

def band_name(key,name):
    if key in ('nsc','des') and name=='y':return 'Y'
    if key=='2mass' and name in ('K','K_s'):return 'Ks'
    if key=='spitzer':
        channel=re.search(r'irac\s*([1-4])',name,re.I)
        if channel:return 'IRAC '+channel[1]
    return name.strip()

def annotate(field,card):
    if card.get('product_kind'):return card
    source=card['source'];key=card['key'];bands=card['bands']
    if key in ('ls-dr10','ls-dr11','hsc-dr3','decaps2'):
        four=(key=='ls-dr10' or 'DESI-Legacy-Surveys/DR11' in source) and field.dec<32.375
        bands='z / i / r / g' if four else 'z / r / g'
        # Empirical coverage from the matching viewer cube supersedes
        # its nominal recipe. DR11 HiPS and the default viewer differ.
        check=get_json(field.folder/'bands'/(key+'.json'))
        if check and source==check['source'] and check['usable']:bands=' / '.join(check['usable'])
    elif source in RECIPES or source in LABELS or key.startswith('hips-'):bands=label(source)
    elif bands=='Single band':bands='Filter undocumented'
    else:bands=' / '.join(band_name(key,s.strip()) for s in bands.split('/'))
    return {**card,'bands':bands}
