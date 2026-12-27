"""Compact sources in the Canadian 408 MHz map: a model from NVSS (1,400 MHz) and LoTSS DR3 (144 MHz), to take them out of the map.
It reads two lists that are not in this package: the NVSS catalog (ra, dec, s = light in mJy, maj = width in arcseconds) and the source list of LoTSS DR3 (ra, dec, ftot = light in mJy, fpk = peak, dcmaj = width in arcseconds)."""
import os, sys, numpy as np, pandas as pd, healpy as hp, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd()); import cgps408 as c; from scipy.spatial import cKDTree
AL=-.73
def sources(cen,rad):
    """position and expected light at 408 MHz (mJy): between NVSS and LoTSS where both see the source, else with the usual slope from the one that does"""
    def cut(t,a,d,r): u=hp.ang2vec(t[a].values,t[d].values,lonlat=True); return t[u@hp.ang2vec(*cen,lonlat=True)>np.cos(np.radians(r))].reset_index(drop=True)
    N=cut(pd.read_parquet('.cache/r7/nvss.parquet'),'ra','dec',rad); L=cut(pd.read_parquet('.cache/cgps408/src_north.parquet',columns=['ra','dec','ftot','fpk','dcmaj']),'ra','dec',rad); L=L[L.ftot>1.5].reset_index(drop=True)
    un=hp.ang2vec(N.ra.values,N.dec.values,lonlat=True); ul=hp.ang2vec(L.ra.values,L.dec.values,lonlat=True) if len(L) else np.zeros((0,3)); S=N.s.values*(408/1400)**AL; how=np.zeros(len(N),int); used=np.zeros(len(L),bool)
    if len(L):
        for i,j in enumerate(cKDTree(ul).query_ball_point(un,2*np.sin(np.radians(45/3600)/2))):
            if j: s144=L.ftot.values[j].sum(); used[j]=True; w=np.log(1400/408)/np.log(1400/144); S[i]=s144**w*N.s.values[i]**(1-w); how[i]=1
        d,_=cKDTree(un).query(ul); used|=d<2*np.sin(np.radians(45/3600)/2); R=L[~used]; return pd.DataFrame(dict(ra=np.r_[N.ra.values,R.ra.values],dec=np.r_[N.dec.values,R.dec.values],s408=np.r_[S,R.ftot.values*(408/144)**AL],how=np.r_[how,np.full(len(R),2)],size=np.r_[N.maj.values,R.dcmaj.values]))
    return pd.DataFrame(dict(ra=N.ra,dec=N.dec,s408=S,how=how,size=N.maj))
def model(p,src,bew=2.8,shift=(0.,0.),reach=2.6):
    """brightness (K) that these sources give on the order-12 pixels p, with a beam of bew arcminutes from east to west and bew/sin(dec) from north to south; shift in arcminutes"""
    ra,de=hp.pix2ang(4096,p,nest=True,lonlat=True); U=np.stack(hp.pix2vec(4096,p,nest=True),-1); T=cKDTree(U); out=np.zeros(len(p)); sd=src.dec.values+shift[1]/60; sa=src.ra.values+shift[0]/60/np.cos(np.radians(src.dec.values)); us=hp.ang2vec(sa,sd,lonlat=True)
    for lo in range(0,len(src),4000):
        J=T.query_ball_point(us[lo:lo+4000],2*np.sin(np.radians(reach*bew*1.25/60)/2))
        for i,j in enumerate(J,lo):
            if not j: continue
            j=np.asarray(j); b2=bew/np.sin(np.radians(sd[i])); dx=((ra[j]-sa[i]+180)%360-180)*np.cos(np.radians(sd[i]))*60; dy=(de[j]-sd[i])*60; out[j]+=1222*src.s408.values[i]/(.408**2*bew*60*b2*60)*np.exp(-4*np.log(2)*((dx/bew)**2+(dy/b2)**2))
    return out
