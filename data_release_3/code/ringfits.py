"""Measures how ring-like a bright glow is, from the full-range LoTSS DR3 FITS tiles (6 arcsec map at 3.2 arcsec per pixel, order 8).
For each glow: the radial profile around the best centre, the rim, the middle and how much of the circle the rim covers. Nothing is kept on disk but small cutouts."""
import numpy as np, rlib, healpy as hp, threading, collections; from scipy import ndimage as nd
rlib.OFFLINE=False
PX=3.2; N=96
def grid(ra,dec,n=N,px=PX):
    g=(np.arange(n)-(n-1)/2)*px/3600; X,Y=np.meshgrid(-g,g); r=np.radians(X); q=np.radians(Y); a0,d0=np.radians(ra),np.radians(dec); den=np.cos(d0)-q*np.sin(d0)
    return np.degrees(a0+np.arctan2(r,den))%360,np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den)))
def cutmany(P,T,out):
    """P: list of (index, ra, dec) whose pictures need the tiles in T (dict number -> array)"""
    for i,ra,dec in P:
        A,D=grid(ra,dec); p=hp.ang2pix(256*512,A,D,nest=True,lonlat=True); t=p//4**9; R,C=rlib.rowcol(p%4**9); f=np.full(p.shape,np.nan,np.float32)
        for n in np.unique(t):
            a=T.get(int(n))
            if a is None: continue
            k=t==n; f[k]=a[R[k],C[k]]
        out[i]=f*1e3
def need(ra,dec):
    A,D=grid(ra,dec); return np.unique(hp.ang2pix(256*512,A[::5,::5],D[::5,::5],nest=True,lonlat=True)//4**9)
yy,xx=np.mgrid[0:N,0:N]
def score(f,rmin=16,rmax=70):
    """f in mJy per 6 arcsec beam. Returns the best ring: value, radius, centre, share of the circle covered, middle and rim levels, peak"""
    ok=np.isfinite(f); 
    if ok.mean()<.8: return None
    g=np.where(ok,f,0); v=f[ok]; q=np.percentile(v,[16,50]); sg=max(q[1]-q[0],.03); bg=q[1]
    med=nd.median_filter(g,size=7); comp=(g-med)>5*sg; m=nd.binary_dilation(comp,iterations=2); w=(~m&ok).astype(float); s=np.where(w>0,g-bg,0)
    s1=nd.gaussian_filter(s,1.6); w1=nd.gaussian_filter(w,1.6); z=np.where(w1>.25,s1/np.maximum(w1,.25),np.nan); best=None; c0=(N-1)/2; o=np.arange(-7,8,1.4)
    for dy in o:
        for dx in o:
            r=np.hypot(xx-c0-dx,yy-c0-dy)*PX
            for R in (18,22,26,30,35,40,46,53,60):
                on=(np.abs(r-R)<4.2)&np.isfinite(z); inn=(r<.45*R)&np.isfinite(z); out=(r>1.55*R)&(r<2.*R)&np.isfinite(z)
                if on.sum()<18 or inn.sum()<6 or out.sum()<20: continue
                a=z[on]; mid=z[inn].mean(); ou=z[out].mean(); th=((np.degrees(np.arctan2(xx[on]-c0-dx,yy[on]-c0-dy))%360)//30).astype(int); sec=np.array([a[th==i].mean() if (th==i).any() else np.nan for i in range(12)])
                rim=np.nanmedian(sec); share=np.nanmean((sec>max(mid,0)+1.2*sg/2.2)&(sec>1.2*sg/2.2)); val=(min(rim-mid,rim-ou*.5)/(sg/2.2))*share
                if best is None or val>best[0]: best=(val,R,dx,dy,share,mid,rim,ou,sg,np.nanmax(z))
    return best
