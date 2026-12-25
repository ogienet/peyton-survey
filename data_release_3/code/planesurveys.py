"""Peyton-R3 and R7, the two shells near the plane, in surveys that keep the wide light of single dishes. Same test as for LOFAR.
Canadian Galactic Plane Survey at 1,420 MHz (beam about 1 arcminute), Effelsberg at 1,408 MHz (9.4) and 2,695 MHz (4.3), Urumqi at 4,800 MHz (9.5)."""
import sys, os, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, healpy as hp, hips, measure, othertest as ot; from scipy.spatial import cKDTree
class Arr:
    """a map on some of the order-12 pixels; everything else is empty"""
    def __init__(s,p,v): o=np.argsort(p); s.p=np.asarray(p)[o]; s.v=np.asarray(v,float)[o]
    def __getitem__(s,q): q=np.asarray(q); i=np.clip(np.searchsorted(s.p,q),0,len(s.p)-1); return np.where(s.p[i]==q,s.v[i],0.)
def load(sv,order,cen,rad,cut=5.,hole=1.3):
    """hole: arcminutes that are left out around pixels that stand cut times the scatter above their surroundings (compact sources)"""
    p=hp.query_disc(4096,hp.ang2vec(*cen,lonlat=True),np.radians(rad),nest=True); ra,de=hp.pix2ang(4096,p,nest=True,lonlat=True); v=hips.sample(sv,order,ra,de).astype(float); ok=np.isfinite(v)&(v!=0); near=np.zeros(len(p),bool)
    if hole:
        U=np.stack(hp.pix2vec(4096,p,nest=True),-1); med=pd.Series(np.where(ok,v,np.nan)).groupby(p>>8).transform('median').values; r=v-med; s=1.48*np.nanmedian(np.abs(r[ok])); hot=ok&(r>cut*s); near=np.isfinite(cKDTree(U[hot]).query(U,distance_upper_bound=2*np.sin(np.radians(hole/60)/2))[0])
    g=ok&~near; return Arr(p,np.where(g,v,0)),Arr(p,g.astype(float))
if __name__=='__main__':
    snr=pd.read_parquet('.cache/known/snr_kernel.parquet'); hii=pd.read_parquet('.cache/known/hii_kernel.parquet'); E=ot.excl(snr,hii,[(62.5,54.2,1.3),(26.5,65.0,.9),(350.87,58.81,2.5),(299.87,40.73,3.),(83.63,22.01,2.),(187.7,12.39,2.),(31.4,64.83,.8),(54.13,45.0,1.)]); P=pd.read_csv('peyton3/tables/thread_paths.csv'); out=[]
    for n,k,i in (('Peyton-R3',dict(wc=.07,ws=(.18,.45)),.0879),('Peyton-R7',dict(wc=.045,ws=(.11,.24)),.1775)):
        g=P[P.number==n]; ra,de=g.ra_deg.values,g.dec_deg.values; cen=(float(ra.mean()),float(de.mean())); t=1222*i/(.144**2*400)*1e3
        for lab,sv,order,nu,beam,u,hole in (('Canadian Galactic Plane Survey','IRAP/ov-gso_P_CGPS_CONT',4,1420,1.,1e3,1.3),('Effelsberg, 21 cm','IRAP/ov-gso_P_EFFELSBERG+EMLS_21cm',3,1408,9.4,1.,0),('Effelsberg, 11 cm','IRAP/ov-gso_P_EFFELSBERG_11cm',3,2695,4.3,1.,0),('Urumqi, 6 cm','IRAP/ov-gso_P_URUMQI',3,4800,9.5,1e-3,0)):
            V,W=load(sv,order,cen,8.5,5.,hole); v,c=measure.strip(V,W,ra,de,**k)
            if not np.isfinite(v): continue
            C=ot.chance(V,W,ra,de,E,n=300,reach=6.,mincov=.7,**k); m,s=ot.rob(C); out.append(dict(number=n,survey=lab,frequency_MHz=nu,beam_arcmin=beam,excess_mK=round(float(v*u),2),middle_of_copies=round(float(m*u),2),scatter_of_copies=round(float(s*u),2),sigma=round(float((v-m)/s),1),copies=len(C),copies_as_high=int((C>=v).sum()),path_covered=round(float(c),2),expected_ordinary_low_mK=round(t*(nu/144)**-3.,2),expected_ordinary_high_mK=round(t*(nu/144)**-2.5,2),expected_warm_gas_mK=round(t*(nu/144)**-2.1,2),copies_low_enough_to_hide_warm_gas=int((C*u<=v*u-t*(nu/144)**-2.1).sum()))); print(out[-1],flush=True)
    pd.DataFrame(out).to_csv('peyton3/tables/galactic_plane_surveys.csv',index=False)
