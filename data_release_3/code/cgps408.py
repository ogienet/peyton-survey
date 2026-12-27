"""Peyton-R3, R4 and R7 at 408 MHz: Canadian Galactic Plane Survey (Tung et al. 2017), beam about 2.8 arcminutes, brightness in kelvins with the wide light of single dishes.
The wide mosaics (15.4 degrees, pixels of 54 arcseconds) are averaged with their own weights on the order-12 pixels of the other tests. The tests are in cgps408joint.py and cgps408final.py."""
import sys, os, json, glob, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, healpy as hp; from astropy.io import fits; from astropy.coordinates import SkyCoord; from scipy.ndimage import map_coordinates; from scipy.spatial import cKDTree
D='.cache/cgps408/'; WIDE=('MC0','MC2','MC1','MC3','MC4','MC5','MCM1','MCM2','C1','C2','C3','C4','C5'); FIND={'Peyton-R3':(30.074,66.770),'Peyton-R7':(329.951,59.262),'Peyton-R4':(81.666,50.864)}
class Arr:
    """a map on some of the order-12 pixels; everything else is empty"""
    def __init__(s,p,v): o=np.argsort(p); s.p=np.asarray(p)[o]; s.v=np.asarray(v,float)[o]
    def __getitem__(s,q): q=np.asarray(q); i=np.clip(np.searchsorted(s.p,q),0,len(s.p)-1); return np.where(s.p[i]==q,s.v[i],0.)
def tile(t,kind='image'): h=fits.open(D+f'CGPS_{t}_408_MHz_{kind}.fits')[0]; return h.header,np.squeeze(h.data).astype(float)
def sample(t,l,b):
    """value and weight of one mosaic at galactic l, b (its grid is linear in l and b)"""
    H,A=tile(t); _,G=tile(t,'wght'); x=((l-H['CRVAL1']+180)%360-180)/H['CDELT1']+H['CRPIX1']-1; y=(b-H['CRVAL2'])/H['CDELT2']+H['CRPIX2']-1; ok=(x>1)&(x<A.shape[1]-2)&(y>1)&(y<A.shape[0]-2); v=np.full(len(l),np.nan); w=np.zeros(len(l)); v[ok]=map_coordinates(A,[y[ok],x[ok]],order=1); w[ok]=map_coordinates(G,[y[ok],x[ok]],order=1); return v,np.where(np.isfinite(v),w,0)
def disc(cen,rad,tiles=WIDE,wmin=.3):
    p=hp.query_disc(4096,hp.ang2vec(*cen,lonlat=True),np.radians(rad),nest=True); ra,de=hp.pix2ang(4096,p,nest=True,lonlat=True); g=SkyCoord(ra,de,unit='deg').galactic; S=np.zeros(len(p)); W=np.zeros(len(p)); used={}
    for t in tiles:
        if not os.path.exists(D+f'CGPS_{t}_408_MHz_wght.fits'): continue
        v,w=sample(t,g.l.deg,g.b.deg); w=np.where(w>wmin,w,0)
        if (w>0).sum(): used[t]=round(float((w>0).mean()),2); S+=np.where(w>0,v*w,0); W+=w
    return p,np.where(W>0,S/np.maximum(W,1e-9),np.nan),W,used
def holes(p,v,cut=5.,hole=2.8):
    """leaves out what lies within hole arcminutes of pixels that stand cut times the scatter above their surroundings (compact sources)"""
    ok=np.isfinite(v); U=np.stack(hp.pix2vec(4096,p,nest=True),-1); med=pd.Series(np.where(ok,v,np.nan)).groupby(p>>8).transform('median').values; r=v-med; s=1.48*np.nanmedian(np.abs(r[ok])); hot=ok&(r>cut*s); near=np.isfinite(cKDTree(U[hot]).query(U,distance_upper_bound=2*np.sin(np.radians(hole/60)/2))[0]) if hot.any() else np.zeros(len(p),bool); g=ok&~near; return Arr(p,np.where(g,v,0)),Arr(p,g.astype(float)),float(s),float(near[ok].mean())
