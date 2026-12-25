"""The threads that shine in visible light on the far-ultraviolet map of GALEX (GR6/7). Same test as for LOFAR."""
import sys, os, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, measure, othersky, othertest as ot, ridge
if __name__=='__main__':
    E=ot.excl(pd.read_parquet('.cache/known/snr_kernel.parquet'),pd.read_parquet('.cache/known/hii_kernel.parquet')); P=pd.read_csv('peyton3/tables/thread_paths.csv'); out=[]
    for n in ('Peyton-R2','Peyton-R1','Peyton-R4','Peyton-R5','Peyton-R6'):
        g=P[P.number==n]; g=g[~g.path.str.contains('circle')]; U=ridge.unit(g.ra_deg.values,g.dec_deg.values); c=U.mean(0); c/=np.linalg.norm(c); cen=(np.degrees(np.arctan2(c[1],c[0]))%360,np.degrees(np.arcsin(c[2]))); V,W,*_=othersky.grab('GALEX/GALEXGR6_7_FUV',5,cen,np.degrees(np.arccos((U@c).min()))+5.6,k5=5.,grow=1)
        for q,h in g.groupby('path'):
            ra,de=h.ra_deg.values,h.dec_deg.values; v,cv=measure.strip(V,W,ra,de); C=ot.chance(V,W,ra,de,E,n=300,reach=4.5,mincov=.5); m,s=ot.rob(C); out.append(dict(number=n,path=q,survey='GALEX (GR6/7), far ultraviolet',excess_counts_per_s_per_pixel=f'{v:.2e}',scatter_of_copies=f'{s:.2e}',sigma=round(float((v-m)/s),1),copies=len(C),copies_as_high=int((C>=v).sum()),path_covered=round(float(cv),2))); print(out[-1],flush=True)
    pd.DataFrame(out).to_csv('.cache/fix/ultraviolet_test.csv',index=False)
