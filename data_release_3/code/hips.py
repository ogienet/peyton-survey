"""Reads pictures of the sky from public HiPS copies at the CDS mirror (alasky.cds.unistra.fr). At most 6 connections."""
import os, io, gzip, threading, numpy as np, requests, time, rlib
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
hp=rlib.hp; BASE='https://alasky.cds.unistra.fr/'; gate=threading.Semaphore(6); TL=threading.local(); PROP={}; MEM={}
def get(u,t=60):
    for k in range(4):
        try:
            if not hasattr(TL,'s'): TL.s=requests.Session()
            with gate: r=TL.s.get(u,timeout=t)
            if r.status_code==404: return None
            if r.status_code in (401,403,429): raise RuntimeError(f'{r.status_code} at {u}')
            if r.status_code==200: return r.content
        except RuntimeError: raise
        except Exception: TL.s=requests.Session()
        time.sleep(1.5*(k+1))
    raise RuntimeError('no answer '+u)
def prop(s):
    if s not in PROP:
        d=get(BASE+s+'/properties'); PROP[s]={a.split('=',1)[0].strip():a.split('=',1)[1].strip() for a in (d or b'').decode(errors='replace').splitlines() if '=' in a and not a.startswith('#')}
    return PROP[s]
def tile(s,o,n,ext='fits'):
    k=(s,o,n,ext)
    if k in MEM: return MEM[k]
    p=f"{rlib.CACHE}/hipsx/{s.replace('/','_')}/N{o}/{n}.{ext}"
    if os.path.exists(p): d=open(p,'rb').read()
    else:
        d=get(f'{BASE}{s}/Norder{o}/Dir{n//10000*10000}/Npix{n}.{ext}') or b''; os.makedirs(os.path.dirname(p),exist_ok=True); open(p,'wb').write(d)
    if not d: a=None
    elif ext=='fits':
        if d[:2]==b'\x1f\x8b': d=gzip.decompress(d)
        h=fits.open(io.BytesIO(d))[0]; a=np.squeeze(h.data).astype(np.float32); b=h.header.get('BLANK'); a=np.where(a==b,np.nan,a) if b is not None else a
    else:
        from PIL import Image; a=np.asarray(Image.open(io.BytesIO(d)))[::-1]
    MEM[k]=a; return a
def sample(s,o,ra,dec,ext='fits',frame=None):
    """map value at every position"""
    ra=np.asarray(ra,float); dec=np.asarray(dec,float); f=frame or prop(s).get('hips_frame','equatorial'); w=int(prop(s).get('hips_tile_width',512)); b=int(np.log2(w)); a1,a2=ra,dec
    if f.startswith('gal'):
        from astropy.coordinates import SkyCoord; c=SkyCoord(ra.ravel(),dec.ravel(),unit='deg').galactic; a1,a2=c.l.deg.reshape(ra.shape),c.b.deg.reshape(ra.shape)
    p=hp.ang2pix(2**(o+b),a1%360,a2,nest=True,lonlat=True); t=p>>(2*b); q=p&(4**b-1); r,c=rlib.rowcol(q,b); u=np.unique(t); out=None
    with ThreadPoolExecutor(6) as ex: T=dict(zip(u,ex.map(lambda n:tile(s,o,int(n),ext),u)))
    for n in u:
        a=T[n]
        if a is None: continue
        if out is None: out=np.full(p.shape+a.shape[2:],np.nan,np.float32)
        k=t==n; out[k]=a[r[k],c[k]]
    return out if out is not None else np.full(p.shape,np.nan,np.float32)
