"""Peyton Survey, round eleven: Euclid's full object list (mer_catalogue_wide_survey) inside the footprint of Roman's field in Reticulum.
usage: mer11.py CENTERS.npy OUT.pkl   (CENTERS: ra, dec of Roman's sky cells, degrees)"""
import os,sys,time,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,concurrent.futures as cf
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_2','code')); import hats
from scipy.spatial import cKDTree
C=np.load(sys.argv[1]); RA=(C[:,0].min()-.1,C[:,0].max()+.1); DE=(C[:,1].min()-.05,C[:,1].max()+.05); t=time.time(); D=np.pi/180
xyz=lambda r,d: np.c_[np.cos(d*D)*np.cos(r*D),np.cos(d*D)*np.sin(r*D),np.sin(d*D)]
TR=cKDTree(xyz(C[:,0],C[:,1])); LIM=2*np.sin(np.radians(.058)/2)
F=hats.files('mer_catalogue_wide_survey'); O=sorted({o for o,_ in F}); P={}
for o in O:
    px=hats.ang2pix_nest(o,C[:,0],C[:,1])
    for dr,dd in ((0,0),(.12,0),(-.12,0),(0,.06),(0,-.06)):
        for p in np.unique(hats.ang2pix_nest(o,C[:,0]+dr,C[:,1]+dd)):
            if (o,int(p)) in F: P[(o,int(p))]=1
print(len(P),'partitions',round(sum(F[p][1] for p in P)/1e9,1),'GB',flush=True)
COL=['object_id','ra','dec','right_ascension_psf_fitting','declination_psf_fitting','vis_det','flux_vis_psf','fluxerr_vis_psf','flux_vis_2fwhm_aper','flux_nir_stack_2fwhm_aper','fluxerr_nir_stack_2fwhm_aper','flux_y_templfit','flux_j_templfit','flux_h_templfit','fluxerr_h_templfit','point_like_prob','spurious_prob','det_quality_flag','gaia_id','fwhm','segmentation_area','deblended_flag']
def one(kr):
    k,r=kr; key,size=F[k]
    for n in range(4):
        try:
            Q=pq.ParquetFile(pa.PythonFile(hats.RF(key,size))); nm=Q.schema_arrow.names; c=[x for x in COL if x in nm]; md=Q.metadata; ix={md.schema.column(q).path:q for q in range(md.num_columns)}
            for col,(lo,hi) in (('ra',RA),('dec',DE)):
                s=md.row_group(r).column(ix[col]).statistics
                if s is not None and s.has_min_max and (s.max<lo or s.min>hi): return None
            T=Q.read_row_group(r,columns=c).to_pandas(); break
        except Exception as e:
            if n==3: print('ERR',k,r,repr(e)[:150],flush=True); return None
            time.sleep(2+2*n)
    T=T[(T.ra>RA[0])&(T.ra<RA[1])&(T.dec>DE[0])&(T.dec<DE[1])]
    if not len(T): return None
    s,_=TR.query(xyz(T.ra.values,T.dec.values),distance_upper_bound=LIM); T=T[np.isfinite(s)]
    for x in T.columns:
        if T[x].dtype=='f8' and x not in ('ra','dec','right_ascension_psf_fitting','declination_psf_fitting'): T[x]=T[x].astype('f4')
    print(k,r,len(T),round(time.time()-t),'s',flush=True); return T
def ng(k): key,size=F[k]; return [(k,r) for r in range(pq.ParquetFile(pa.PythonFile(hats.RF(key,size))).metadata.num_row_groups)]
with cf.ThreadPoolExecutor(6) as ex: J=[x for l in ex.map(ng,list(P)) for x in l]
print(len(J),'row groups',flush=True)
with cf.ThreadPoolExecutor(3) as ex: R=[x for x in ex.map(one,J) if x is not None and len(x)]
A=pd.concat(R,ignore_index=True).drop_duplicates('object_id'); A.to_pickle(sys.argv[2]); print('DONE',len(A),round(time.time()-t),'s',A.memory_usage().sum()/1e6,'MB',flush=True)
