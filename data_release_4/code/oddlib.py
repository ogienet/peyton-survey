"""Peyton Survey IV: footprints, sizes and pictures of oddly shaped galaxies in Euclid pictures.
A "stamp" is a dict with x, y (position on the tile), h (half size in pixels of 0.1 arcsec) and b, the pictures of the bands (north up, east left, microjansky per pixel)."""
import numpy as np, cv2
from scipy import ndimage as ndi
from scipy.spatial import ConvexHull
PIX=.1; SM=1.6                                    # arcseconds per pixel; smoothing of the visible picture (sigma, pixels)
def flux(mu): return 10**(-.4*(mu-23.9))*PIX**2   # surface brightness (AB mag per square arcsecond) -> microjansky per pixel
def smooth(s,sm=SM):
    a=np.nan_to_num(np.asarray(s['b']['VIS'],'f4')); ok=a!=0; g=cv2.GaussianBlur(a,(0,0),sm); n=max(8,min(a.shape)//25)
    e=np.concatenate([g[:n].ravel(),g[-n:].ravel(),g[:,:n].ravel(),g[:,-n:].ravel()]); k=np.concatenate([ok[:n].ravel(),ok[-n:].ravel(),ok[:,:n].ravel(),ok[:,-n:].ravel()]); e=e[k] if k.sum()>50 else e
    m=np.percentile(e,40); lo=e[e<=m]; ns=1.4826*np.median(np.abs(lo-m)); return g-m,float(ns),ok
def region(g,T,c=None,r=7):
    """connected light above T that holds the middle of the stamp (or the nearest such light within r pixels)"""
    M=g>T; L,n=ndi.label(M,np.ones((3,3))); h=g.shape[0]//2; cx,cy=c or (h,h); w=L[max(0,int(cy)-r):int(cy)+r+1,max(0,int(cx)-r):int(cx)+r+1]; w=w[w>0]
    return None if not w.size else L==np.bincount(w).argmax()
def feret(B):
    """longest distance between two points of the region, pixels, with its ends"""
    ys,xs=np.where(B); P=np.c_[xs,ys].astype(float)
    if len(P)<4: return 0.,(0,0),(0,0)
    try: V=P[ConvexHull(P).vertices]
    except Exception: V=P
    d=np.hypot(V[:,None,0]-V[None,:,0],V[:,None,1]-V[None,:,1]); i,j=np.unravel_index(d.argmax(),d.shape); return float(d[i,j])+1.,tuple(V[i]),tuple(V[j])
def footprint(s,mu=25.5,nsig=3.):
    """the shape's light down to a surface brightness of mu (or nsig times the noise, if that is brighter)"""
    g,ns,ok=smooth(s); T=max(flux(mu),nsig*ns); B=region(g,T)
    if B is None: return None
    h=g.shape[0]//2; D,p,q=feret(B); F=ndi.binary_fill_holes(B); ys,xs=np.where(B); hull=0.
    try: hull=ConvexHull(np.c_[xs,ys].astype(float)).volume
    except Exception: pass
    edge=bool(B[0].any() or B[-1].any() or B[:,0].any() or B[:,-1].any()); k=np.argmax(np.where(B,g,-1)); py,px=np.unravel_index(k,g.shape)
    yy,xx=np.indices(g.shape); near=np.hypot(xx-h,yy-h)<=8; own=float(g[near].max()); return dict(level=23.9-2.5*np.log10(T/PIX**2),extent=D*PIX,ends=(p,q),area=float(B.sum())*PIX**2,solidity=float(B.sum())/max(hull,1.),hole=float((F&~B).sum())*PIX**2,edge=edge,peak=(int(px)-h,int(py)-h),peakratio=float(g[py,px])/max(own,1e-9),mask=B,noise=23.9-2.5*np.log10(max(ns,1e-9)/PIX**2))
