"""Measures the very wide, faint radio galaxies: light at 144 MHz without the sources that lie in front of them or behind, area, longest extent."""
import sys, os, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, rlib, gridpic; from scipy import ndimage as nd; from scipy.spatial import ConvexHull; from scipy.spatial.distance import pdist; from astropy.wcs import WCS; from astropy.cosmology import FlatLambdaCDM
COS=FlatLambdaCDM(70,.3)
def clean(ra,dec,size,smooth=60.,k=4.):
    """LoTSS 20 arcsecond map with compact sources cut out, and the same smoothed; mJy per 20 arcsecond beam"""
    a,h=rlib.cutout(ra,dec,size,'dr3-low'); px=abs(h['CDELT2'])*3600; a=a*1e3; ok=np.isfinite(a); b=np.where(ok,a,0); wide=nd.median_filter(b[::3,::3],int(150/px/3)*2+1); wide=nd.zoom(wide,(a.shape[0]/wide.shape[0],a.shape[1]/wide.shape[1]),order=1); r=b-wide; s=1.48*np.median(np.abs(r[ok])); m=nd.binary_dilation(r>k*s,iterations=int(round(16/px)))&ok; hot=nd.binary_dilation(r>60*s,iterations=int(round(70/px))); g=ok&~m&~hot
    w=nd.gaussian_filter(g.astype(float),smooth/px/2.355); f=nd.gaussian_filter(np.where(g,b,0),smooth/px/2.355)/np.maximum(w,.02); f[w<.02]=np.nan; return b,g,f,h,px,s
def measure(ra,dec,size,seeds,sky=None,z=None,cut=3.,smooth=60.,join=0):
    b,g,f,h,px,s=clean(ra,dec,size,smooth); n=b.shape[0]; w=WCS(h).celestial; yy,xx=np.mgrid[0:n,0:b.shape[1]]; A,D=w.all_pix2world(xx,yy,0); x,y=[np.asarray(q)*60 for q in gridpic.xy(ra,dec,A,D)]; F=np.where(np.isfinite(f),f,np.nanmedian(f))
    q=np.nanpercentile(F,[16,50]); base,sg=q[1],q[1]-q[0]
    for _ in range(4):          # the sky level and scatter outside the lobes
        o=F<base+2.5*sg; base=np.median(F[o]); sg=1.05*np.median(np.abs(F[o]-base))*1.48
    m=F-base>cut*sg
    m0=m
    if join: m=nd.binary_closing(m,iterations=int(join*60/px))     # joins pieces that belong together; the outline itself stays that of the light
    lab,k=nd.label(m); keep=np.zeros(k+1,bool)
    for sr,sd in seeds: X,Y=[float(np.ravel(v)[0])*60 for v in gridpic.xy(ra,dec,np.array([sr]),np.array([sd]))]; i=np.unravel_index(np.argmin((x-X)**2+(y-Y)**2),x.shape); keep[lab[i]]=True
    keep[0]=False; R=keep[lab]&m0; l2,k2=nd.label(R); ar=np.bincount(l2.ravel())*(px/60)**2; ar[0]=0; R=nd.binary_fill_holes((ar>=4.)[l2]);     # pieces below 4 square arcminutes don't count
    beam=1.1331*(20/60)**2; area=R.sum()*(px/60)**2; mean=(b[R&g]-base).mean(); S=mean*area/beam; pts=np.stack([x[R],y[R]],1); H=pts[ConvexHull(pts).vertices]; dd=pdist(H); las=dd.max(); i,j=np.triu_indices(len(H),1); k_=dd.argmax(); e1,e2=H[i[k_]],H[j[k_]]
    o=dict(flux_144_mJy=round(float(S)),area_arcmin2=round(float(area)),size_arcmin=round(float(las),1),mean_brightness_uJy_per_beam=round(float(mean*1e3)),noise_smoothed_uJy_per_beam=round(float(sg*1e3)),height=round(float(mean/sg),1),position_angle=round(float(np.degrees(np.arctan2(e2[0]-e1[0],e2[1]-e1[1]))%180)),share_masked=round(float((~g[R]).mean()),2))
    if z: o['size_kpc']=round(float(las*COS.kpc_proper_per_arcmin(z).value)); o['power_144_W_per_Hz']=f"{S*1e-29*4*np.pi*(COS.luminosity_distance(z).value*3.0857e22)**2/(1+z)**.2:.2e}"
    return o,dict(b=b,g=g,F=F-base,R=R,x=x,y=y,sg=sg,A=A,D=D,px=px)
if __name__=='__main__':
    o,_=measure(113.56,23.10,64,[(113.45,23.03),(113.70,23.22)],z=.02945); print(o)
