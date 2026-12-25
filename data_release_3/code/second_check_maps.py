
"""Helpers of the second check of the widest glows, written from scratch by the instance of the AI that made it."""
import numpy as np, warnings
warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd
D='.cache/check3/maps/'
F={'R30':(113.56,23.10,64),'R31':(357.99,14.75,46),'R32':(271.90,56.50,48),'R33':(69.70,9.96,58),'R34':(330.69,11.91,36),'R35':(73.87,59.78,42),'R36':(261.85,58.60,46),'R37':(25.23,42.83,40)}
def load(k,which='dr3-low'):
    h=fits.open(D+f'{k}_{which}.fits')[0]
    a=np.array(h.data,dtype='f8')*1e3            # mJy/beam
    w=WCS(h.header); px=abs(h.header['CDELT2'])*3600; b=h.header['BMAJ']*3600
    return a,w,px,b
def rob(a):
    a=a[np.isfinite(a)]; m=np.median(a); return m,1.4826*np.median(np.abs(a-m))
def clipstat(a,n=8,s=3.0):
    a=a[np.isfinite(a)].ravel()
    for _ in range(n):
        m=np.median(a); sg=1.4826*np.median(np.abs(a-m)); a=a[np.abs(a-m)<s*sg]
    return a.mean(),a.std()
def nconv(a,mask,fwhm_px,minw=0.05):
    """smoothing that ignores masked pixels (normalised convolution)"""
    g=(~mask).astype(float); v=np.where(mask,0,a); s=fwhm_px/2.3548
    n=nd.gaussian_filter(v,s); d=nd.gaussian_filter(g,s); return np.where(d>minw,n/np.maximum(d,1e-6),np.nan),d
def localmed(a,box_px,step):
    """median in a box, computed on a coarse grid and interpolated (fast)"""
    ny,nx=a.shape; ys=np.arange(step//2,ny,step); xs=np.arange(step//2,nx,step); m=np.zeros((len(ys),len(xs))); r=box_px//2
    for i,y in enumerate(ys):
        for j,x in enumerate(xs): m[i,j]=np.nanmedian(a[max(0,y-r):y+r+1,max(0,x-r):x+r+1])
    yy,xx=np.mgrid[0:ny,0:nx]; return nd.map_coordinates(m,[(yy-step/2)/step,(xx-step/2)/step],order=1,mode='nearest')
def localrms(a,box_px,step):
    ny,nx=a.shape; ys=np.arange(step//2,ny,step); xs=np.arange(step//2,nx,step); m=np.zeros((len(ys),len(xs))); r=box_px//2
    for i,y in enumerate(ys):
        for j,x in enumerate(xs):
            b=a[max(0,y-r):y+r+1:3,max(0,x-r):x+r+1:3]; q=np.nanmedian(b); m[i,j]=1.4826*np.nanmedian(np.abs(b-q))
    yy,xx=np.mgrid[0:ny,0:nx]; return nd.map_coordinates(m,[(yy-step/2)/step,(xx-step/2)/step],order=1,mode='nearest')
def sharp_model(k,nsig=5.0,grow=2,medbox=60.0):
    """compact light of the sharp map (above nsig local noise after taking off a wide median), brought to 20 arcsec and onto the coarse grid.
    returns model (mJy per 20 arcsec beam), and the mask on the sharp grid"""
    H,wh,ph,bh=load(k,'dr3-high'); L,wl,pl,bl=load(k)
    med=localmed(H,int(medbox/ph),int(medbox/ph/3)); R=H-med; s=localrms(R,int(180/ph),int(60/ph))
    seed=R>nsig*s; low=R>2.0*s                    # islands: seed at nsig, down to 2 sigma, connected
    lab,n=nd.label(low); keep=np.unique(lab[seed]); m=np.isin(lab,keep[keep>0]); m=nd.binary_dilation(m,iterations=grow)
    C=np.where(m,R,0); f=np.sqrt(20.0**2-bh**2)/2.3548/ph; C=nd.gaussian_filter(C,f)*(20.0**2/bh**2)
    ny,nx=L.shape; yy,xx=np.mgrid[0:ny,0:nx]; ra,de=wl.all_pix2world(xx,yy,0); X,Y=wh.all_world2pix(ra,de,0); M=nd.map_coordinates(C,[Y,X],order=1,mode='constant',cval=0)
    return M,m,R,s
def sepdeg(r1,d1,r2,d2):
    r1,d1,r2,d2=map(np.radians,(r1,d1,r2,d2)); return np.degrees(2*np.arcsin(np.sqrt(np.sin((d2-d1)/2)**2+np.cos(d1)*np.cos(d2)*np.sin((r2-r1)/2)**2)))
