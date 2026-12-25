"""Peyton-R3 and R7 in the four surveys of the plane, on the same copies: how much do the surveys have in common, and how rare is the excess when they are taken together?"""
import sys, os, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, measure, othertest as ot, planesurveys as ps
S=(('Canadian','IRAP/ov-gso_P_CGPS_CONT',4,1.3),('Effelsberg 21 cm','IRAP/ov-gso_P_EFFELSBERG+EMLS_21cm',3,0),('Effelsberg 11 cm','IRAP/ov-gso_P_EFFELSBERG_11cm',3,0),('Urumqi 6 cm','IRAP/ov-gso_P_URUMQI',3,0))
snr=pd.read_parquet('.cache/known/snr_kernel.parquet'); hii=pd.read_parquet('.cache/known/hii_kernel.parquet'); E=ot.excl(snr,hii,[(62.5,54.2,1.3),(26.5,65.0,.9),(350.87,58.81,2.5),(299.87,40.73,3.),(83.63,22.01,2.),(187.7,12.39,2.),(31.4,64.83,.8),(54.13,45.0,1.)]); P=pd.read_csv('peyton3/tables/thread_paths.csv')
for n,k in (('Peyton-R3',dict(wc=.07,ws=(.18,.45))),('Peyton-R7',dict(wc=.045,ws=(.11,.24)))):
    g=P[P.number==n]; ra,de=g.ra_deg.values,g.dec_deg.values; cen=(float(ra.mean()),float(de.mean())); M=[ps.load(sv,o,cen,8.5,5.,h) for _,sv,o,h in S]; real=np.array([measure.strip(V,W,ra,de,**k)[0] for V,W in M]); rng=np.random.default_rng(5); C=[]; t=0
    while len(C)<300 and t<9000:
        t+=1; a,b=rng.uniform(-6,6,2)
        if np.hypot(a,b)<.8: continue
        q=measure.move(ra,de,a,b,rng.uniform(-180,180))
        if ot.hit(*q,E)>.04: continue
        r=[measure.strip(V,W,*q,**k) for V,W in M]
        if all(np.isfinite(v) and c>.6 for v,c in r): C.append([v for v,c in r])
    C=np.array(C); q=np.percentile(C,[15.87,50,84.13],axis=0); s=(q[2]-q[0])/2; Z=(C-q[1])/s; z=(real-q[1])/s; print(n,len(C),'copies; sigma',dict(zip([x[0] for x in S],z.round(1).tolist()))); print(pd.DataFrame(Z).corr('spearman').round(2).to_string(header=False)); print('mean of the four: find %.2f, copies as high %d of %d'%(z.mean(),(Z.mean(1)>=z.mean()).sum(),len(C)),flush=True)
