"""Pictures for checking a find: radio at two sharpnesses beside the optical sky, and lookups in lists of known things."""
import io, os, numpy as np, urllib.request, urllib.parse, time, threading, rlib
from PIL import Image, ImageDraw
import matplotlib; CM=matplotlib.colormaps['inferno']
gl=threading.Semaphore(4)
def fetch(u,t=60,tries=3):
    for k in range(tries):
        try:
            with gl: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-urllib (survey check)'}),timeout=t).read()
        except Exception as e: err=e; time.sleep(1.5*(k+1))
    return None
def optical(ra,dec,size,n=400):
    """colour picture: Legacy Surveys DR10, else Pan-STARRS"""
    p=f'{rlib.CACHE}/opt'; os.makedirs(p,exist_ok=True); f=f'{p}/{ra:.4f}_{dec:.4f}_{size:.1f}_{n}.jpg'
    if os.path.exists(f): return Image.open(f).convert('RGB'),open(f+'.txt').read()
    ps=size*60/n
    for lay in ('ls-dr10','ls-dr9-north'):
        d=fetch(f'https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra:.5f}&dec={dec:.5f}&layer={lay}&pixscale={ps:.3f}&size={n}')
        if d and d[:2]==b'\xff\xd8':
            im=Image.open(io.BytesIO(d)).convert('RGB')
            if np.asarray(im).std()>3: im.save(f,quality=92); open(f+'.txt','w').write(lay); return im,lay
    t=fetch(f'https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra={ra}&dec={dec}&filters=gri')
    if t:
        L=[l.split() for l in t.decode().splitlines()[1:]]; F={l[4]:l[7] for l in L if len(l)>7}
        if len(F)==3:
            s=int(size*60/.25); d=fetch(f'https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra={ra}&dec={dec}&size={s}&output_size={n}&format=jpg&red={F["i"]}&green={F["r"]}&blue={F["g"]}',90)
            if d and d[:2]==b'\xff\xd8': im=Image.open(io.BytesIO(d)).convert('RGB'); im.save(f,quality=92); open(f+'.txt','w').write('PS1'); return im,'PS1'
    return Image.new('RGB',(n,n),(40,40,40)),'none'
def radio(ra,dec,size,n=400,which='dr3-low',vmax=None,smooth=0,ret=False):
    a,h=rlib.cutout(ra,dec,size,which)
    if a is None: return (Image.new('RGB',(n,n)),None,None) if ret else Image.new('RGB',(n,n))
    a=a*1e3; q=np.nanpercentile(a,[16,50]); s=max(q[1]-q[0],1e-3)
    if smooth: from scipy import ndimage as nd; a=nd.gaussian_filter(np.nan_to_num(a),smooth)
    vm=vmax or max(6*s,np.nanpercentile(a,99)); v=np.nan_to_num((a-q[1]+s)/(vm+s)); im=Image.fromarray((CM(np.clip(v,0,1)**.8)[::-1,:,:3]*255).astype(np.uint8)).resize((n,n),Image.BICUBIC)
    return (im,s,vm) if ret else im
def panel(ra,dec,size=6,n=400,title='',vlow=None,vhigh=None,path=None):
    A,s1,v1=radio(ra,dec,size,n,'dr3-low',vlow,ret=True); B,s2,v2=radio(ra,dec,size,n,'dr3',vhigh,ret=True); C,l=optical(ra,dec,size,n)
    S=Image.new('RGB',(3*n+8,n+18),(20,20,20)); S.paste(A,(0,18)); S.paste(B,(n+4,18)); S.paste(C,(2*n+8,18)); d=ImageDraw.Draw(S)
    d.text((3,3),f'{title}  {ra:.4f} {dec:+.4f}  {size}arcmin  low: noise {s1 and round(s1,3)}, top {v1 and round(v1,2)} mJy   high: noise {s2 and round(s2,3)}, top {v2 and round(v2,2)}   optical {l}',fill=(255,255,255))
    if path: S.save(path,quality=85)
    return S

def rgb(ra,dec,size,n=112,px=None,vl=0.9,vh=0.45,adapt=True):
    """one picture: glow that only the 20 arcsec map sees is orange, compact sources are white"""
    px=px or size*60/n; l=rlib.field('low',ra,dec,size,px); h=rlib.field('high',ra,dec,size,px)
    if adapt:
        q=np.nanpercentile(l,[16,50]) if np.isfinite(l).any() else [0,0.1]; s=max(q[1]-q[0],.03); l=l-q[1]; vl=max(vl*.5,min(1.15,7*s)); q=np.nanpercentile(h,[16,50]) if np.isfinite(h).any() else [0,.05]; s=max(q[1]-q[0],.015); h=h-q[1]; vh=max(.3,9*s)
    L=np.clip(np.nan_to_num(l)/vl+.06,0,1)**.8; H=np.clip(np.nan_to_num(h)/vh-.1,0,1); im=np.stack([L,np.clip(.55*L**1.3+.6*H,0,1),np.clip(.18*L**2+H,0,1)],-1)[::-1]; return (im*255).astype(np.uint8)
def dense(items,path,size=6.0,cell=112,cols=12,q=82):
    rows=-(-len(items)//cols); S=Image.new('RGB',(cols*(cell+3),rows*(cell+14)),(60,60,60)); d=ImageDraw.Draw(S)
    for i,it in enumerate(items):
        z=it.get('size',size); im=Image.fromarray(rgb(it['ra'],it['dec'],z,cell)); x,y=(i%cols)*(cell+3),(i//cols)*(cell+14); S.paste(im,(x,y+12)); d.text((x+1,y),str(it.get('label',i)),fill=(255,255,255))
    S.save(path,quality=q)
