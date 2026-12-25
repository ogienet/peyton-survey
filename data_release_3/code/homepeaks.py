"""Does a radio peak sit on the likely home galaxy of each odd shape? LOFAR's 6 arcsecond map, and how often a random place inside the same shape lies as close to a peak."""
import sys, os, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, rlib, oddlist, oddmeas, gridpic; from scipy import ndimage as nd; from scipy.spatial import cKDTree; from astropy.wcs import WCS
def peaks(ra,dec,size):
    """local maxima above 5 times the noise in the 6 arcsecond map, as offsets in arcseconds from a place, read between the pixels"""
    a,h=rlib.cutout(ra,dec,size,'dr3'); q=np.nanpercentile(a,[16,50]); s=q[1]-q[0]; f=np.nan_to_num(a-q[1]); m=(f==nd.maximum_filter(f,5))&(f>5*s); y,x=np.nonzero(m); w=WCS(h).celestial; X,Y=[],[]
    for j,i in zip(y,x):
        if not (0<j<f.shape[0]-1 and 0<i<f.shape[1]-1): continue
        dx=.5*(f[j,i-1]-f[j,i+1])/(f[j,i-1]-2*f[j,i]+f[j,i+1]); dy=.5*(f[j-1,i]-f[j+1,i])/(f[j-1,i]-2*f[j,i]+f[j+1,i]); X.append(i+dx); Y.append(j+dy)
    A,D=w.all_pix2world(X,Y,0); u,v=gridpic.xy(ra,dec,A,D); return np.stack([np.asarray(u),np.asarray(v)],1)*3600
if __name__=='__main__':
    out=[]; rng=np.random.default_rng(4)
    for o in oddlist.ODD:
        if not o['host']: continue
        r,d=o['host'][:2]; K=peaks(r,d,2*o['R']+4); T=cKDTree(K); near=float(T.query([0.,0.])[0]); _,v,big,x,y,sg=oddmeas.measure(o['ra'],o['dec'],o['R'],[tuple(e) for e in o['ex']],None,o['seeds'],full=True); j=rng.choice(np.flatnonzero(big),2000); g=np.stack([x.ravel()[j]+rng.uniform(-.75,.75,2000)/60,y.ravel()[j]+rng.uniform(-.75,.75,2000)/60],1)*60
        # both maps are laid out with east positive; shift the random places from the shape's center to the galaxy
        ex,ey=gridpic.xy(r,d,np.array([o['ra']]),np.array([o['dec']])); g=g+np.array([float(ex[0]),float(ey[0])])*3600; share=float((T.query(g)[0]<=2.5).mean()); out.append(dict(number=o['number'],nearest_radio_peak_to_home_arcsec=round(near,1),random_places_within_2_5_arcsec=round(share,3),peaks=len(K))); print(out[-1],flush=True)
    d=pd.DataFrame(out); d.to_csv('.cache/fix/home_peaks.csv',index=False); print((d.nearest_radio_peak_to_home_arcsec<=2.5).sum(),'of',len(d),'within 2.5 arcseconds; random places',d.random_places_within_2_5_arcsec.min(),'to',d.random_places_within_2_5_arcsec.max())
