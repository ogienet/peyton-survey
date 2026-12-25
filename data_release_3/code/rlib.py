"""Reads the public LoTSS DR3 sky tiles (HiPS) and cutouts. At most 8 connections at a time."""
import os, io, gzip, time, threading, itertools, numpy as np, urllib.request, urllib.parse, urllib.error
try: import healpy as hp
except ImportError: import hpmini as hp
from astropy.io import fits
ROOT='https://lofar-surveys.org/public_hips/'
MAPS={'low':ROOT+'LoTSS_DR3_low_hips','high':ROOT+'LoTSS_DR3_high_hips','glow':ROOT+'LoTSS-DR3_RadioUNet0.9_HiPS'}
CACHE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'.cache')
gate=threading.Semaphore(8)
TL=threading.local()
def get(url,timeout=90,tries=4):
    """one page, over a connection that each thread keeps open"""
    import requests
    for k in range(tries):
        try:
            if not hasattr(TL,'s'): TL.s=requests.Session()
            with gate: r=TL.s.get(url,timeout=timeout)
            if r.status_code==404: return None
            if r.status_code in (401,403,429): raise urllib.error.HTTPError(url,r.status_code,'refused',None,None)
            if r.status_code==200: return r.content
            time.sleep(2*(k+1))
        except urllib.error.HTTPError: raise
        except Exception: TL.s=requests.Session(); time.sleep(2*(k+1))
    raise RuntimeError('no answer: '+url)
OFFLINE=False
def tile(which,order,npix,ext='fits',keep=True):
    p=f'{CACHE}/hips/{which}/N{order}/{npix}.{ext}'
    if os.path.exists(p): d=open(p,'rb').read()
    elif OFFLINE: return None
    else:
        d=get(f'{MAPS[which]}/Norder{order}/Dir{npix//10000*10000}/Npix{npix}.{ext}')
        if d is None: d=b''
        if keep:
            os.makedirs(os.path.dirname(p),exist_ok=True); open(p+'.part','wb').write(d); os.replace(p+'.part',p)
    if not d: return None
    if ext!='fits': return d
    if d[:2]==b'\x1f\x8b': d=gzip.decompress(d)
    return fits.open(io.BytesIO(d))[0].data
def spread(v):
    v=np.asarray(v,dtype=np.int64); r=np.zeros_like(v)
    for b in range(16): r|=((v>>b)&1)<<(2*b)
    return r
def cutout(ra,dec,size,which='dr3-low'):
    """FITS cutout from the survey's own service; size in arcminutes."""
    q=urllib.parse.urlencode({'pos':f'{ra:.6f} {dec:+.6f}','size':f'{size}'})
    d=get(f'https://lofar-surveys.org/{which}-cutout.fits?{q}')
    if not d: return None,None
    h=fits.open(io.BytesIO(d)); return np.squeeze(h[0].data).astype('f4'),h[0].header

SUB={}
def sub_index(p=9):
    """nested sub-pixel number of every (row, column) of a 512 by 512 sky tile"""
    if p not in SUB:
        w=2**p; r,c=np.mgrid[0:w,0:w]; SUB[p]=spread(w-1-r)|(spread(c)<<1)
    return SUB[p]
def rowcol(sub,p=9):
    """inverse of sub_index"""
    sub=np.asarray(sub,dtype=np.int64); r=np.zeros_like(sub); c=np.zeros_like(sub)
    for b in range(p): r|=((sub>>(2*b))&1)<<b; c|=((sub>>(2*b+1))&1)<<b
    return 2**p-1-r,c
def glowmask(order,npix):
    """True where the AI's map marks faint glow (its value above 0.9)"""
    from PIL import Image
    d=tile('glow',order,npix,'png')
    if not d: return None
    return np.asarray(Image.open(io.BytesIO(d)))[::-1,:,-1]>0   # PNG tiles are stored top to bottom, FITS tiles bottom to top
def glow_near(ra,dec,rad,order=7):
    """share of the pixels within rad arcseconds that are marked, None outside the map"""
    ns=2**(order+9); v=hp.ang2vec(ra,dec,lonlat=True); px=hp.query_disc(ns,v,np.radians(rad/3600),nest=True)
    t=px//4**9; r,c=rowcol(px%4**9); m=np.zeros(len(px),bool); ok=False
    for n in np.unique(t):
        g=glowmask(order,int(n))
        if g is None: continue
        ok=True; k=t==n; m[k]=g[r[k],c[k]]
    return float(m.mean()) if ok else None

from functools import lru_cache
@lru_cache(maxsize=160)
def grey(which,npix,order=6):
    """preview tile as float32 mJy/beam in FITS row order, NaN where empty; the previews run linearly from -0.5 to 1.2 mJy/beam"""
    from PIL import Image
    d=tile(which,order,npix,'jpg')
    if not d: return None
    a=np.asarray(Image.open(io.BytesIO(d)).convert('L'))[::-1]
    return a
def field(which,ra,dec,size,px=5.0,order=6,lut=True):
    """north-up, east-left picture around a position, size in arcminutes, px in arcseconds, from the preview tiles"""
    n=int(round(size*60/px)); g=(np.arange(n)-(n-1)/2)*px/3600; X,Y=np.meshgrid(-g,g)       # X grows to the left (east)
    r=np.radians(X); q=np.radians(Y); a0,d0=np.radians(ra),np.radians(dec); den=np.cos(d0)-q*np.sin(d0)
    A=np.degrees(a0+np.arctan2(r,den)); D=np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den)))
    p=hp.ang2pix(2**(order+9),A%360,D,nest=True,lonlat=True); t=p//4**9; R,C=rowcol(p%4**9); out=np.zeros(p.shape,np.uint8); has=np.zeros(p.shape,bool)
    for m in np.unique(t):
        T=grey(which,int(m),order)
        if T is None: continue
        k=t==m; out[k]=T[R[k],C[k]]; has[k]=True
    return np.where(has,out/255*1.7-0.5,np.nan).astype(np.float32) if lut else out
def sheet(items,path,which=('low','high'),size=5.0,px=4.0,cols=6,scale=1,vmax=(1.0,0.5),label=None,cell=150):
    """contact sheet for the eye: one cell a position, its pictures side by side, number and label on top"""
    from PIL import Image,ImageDraw
    import matplotlib; cm=matplotlib.colormaps['inferno']
    w=len(which)*cell+6; h=cell+16; rows=-(-len(items)//cols); S=Image.new('RGB',(cols*w,rows*h),(30,30,30)); dr=ImageDraw.Draw(S)
    for i,it in enumerate(items):
        x0=(i%cols)*w; y0=(i//cols)*h
        for j,wh in enumerate(which):
            f=field(wh,it['ra'],it['dec'],size if np.isscalar(size) else size[j],px)
            v=np.nan_to_num((f+0.1*vmax[j])/(1.1*vmax[j]),nan=0); im=Image.fromarray((cm(np.clip(v,0,1))[::-1,:,:3]*255).astype(np.uint8)).resize((cell,cell),Image.BICUBIC)
            S.paste(im,(x0+j*cell+j*2,y0+15))
        dr.text((x0+2,y0+2),str(it.get('label',i)),fill=(255,255,255))
    S.save(path,quality=80) if path.endswith('.jpg') else S.save(path)

def fields2(ra,dec,size,px=6.0,order=6,whichs=('low','high')):
    """the same picture as field(..., lut=False), for several maps at once"""
    n=int(round(size*60/px)); g=(np.arange(n)-(n-1)/2)*px/3600; X,Y=np.meshgrid(-g,g); r=np.radians(X); q=np.radians(Y); a0,d0=np.radians(ra),np.radians(dec); den=np.cos(d0)-q*np.sin(d0)
    A=np.degrees(a0+np.arctan2(r,den)); D=np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den)))
    p=hp.ang2pix(2**(order+9),A%360,D,nest=True,lonlat=True); t=p>>18; R,C=rowcol(p&262143); u,iv=np.unique(t,return_inverse=True); iv=iv.reshape(t.shape); fl=R*512+C; out=[]
    for w in whichs:
        T=[grey(w,int(m),order) for m in u]; stk=np.stack([x if x is not None else np.zeros((512,512),np.uint8) for x in T]).reshape(len(u),-1); out.append(stk[iv,fl])
    return out
