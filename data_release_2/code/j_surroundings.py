# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""Peyton Survey II: every cataloged source within 6 arcminutes of each ring galaxy, with photometric redshift, for the test of the neighborhoods"""
import sys,os,time,pickle; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); D=os.environ.get('PEYTON_WORK','working_data')+'/euclid'; os.makedirs(D,exist_ok=True); import numpy as np,pandas as pd,hats,pyarrow as pa,pyarrow.parquet as pq,concurrent.futures as cf
Z=np.load(D+'/env_ids.npz'); COL=['object_id','ra_from_object_id','dec_from_object_id','phz_median','phz_70_int','phz_classification','phz_flags','flux_vis_unif','flux_h_unif']; F_=hats.files('phz_photo_z_wide'); O=sorted({o for o,_ in F_}); R0=6.; t=time.time(); OUT=D+'/env'; os.makedirs(OUT,exist_ok=True)
g=np.arange(-R0-.3,R0+.31,.33); gx,gy=np.meshgrid(g,g); ok=np.hypot(gx,gy)<=R0+.4; gx,gy=gx[ok]/60,gy[ok]/60
def one(k):
    i,r0,d0=int(Z['i'][k]),float(Z['ra'][k]),float(Z['dec'][k]); f=f'{OUT}/{i}.pkl'
    if os.path.exists(f): return 0
    d=d0+gy; r=(r0+gx/np.cos(np.radians(d)))%360; parts=set()
    for o in O:
        for p in set(hats.ang2pix_nest(o,r,d).tolist()):
            if (o,p) in F_: parts.add((o,p))
    h=np.unique(hats.ang2pix_nest(13,r,d)); lo,hi=h<<32,(h+1)<<32; out=[]
    for P in parts:
        key,size=F_[P]; Q=pq.ParquetFile(pa.PythonFile(hats.RF(key,size))); md=Q.metadata; hj=[q for q in range(md.num_columns) if md.schema.column(q).path=='_healpix_29'][0]
        for rg in range(md.num_row_groups):
            st=md.row_group(rg).column(hj).statistics
            if st is not None and not ((hi>st.min)&(lo<=st.max)).any(): continue
            T=Q.read_row_group(rg,columns=COL).to_pandas(); s=np.hypot(((T.ra_from_object_id-r0+180)%360-180)*np.cos(np.radians(d0)),T.dec_from_object_id-d0)*60; T=T[(s<R0)&(T.flux_vis_unif>0.6)].copy(); T['sep']=s[T.index]*60; out.append(T)
    T=pd.concat(out,ignore_index=True) if out else pd.DataFrame(); 
    if len(T): T['lo']=[float(v[0]) for v in T.phz_70_int]; T['hi']=[float(v[1]) for v in T.phz_70_int]; T=T.drop(columns=['phz_70_int'])
    T.to_pickle(f+'.tmp'); os.replace(f+'.tmp',f); return len(T)
with cf.ThreadPoolExecutor(8) as ex:
    for n,(k,v) in enumerate(zip(range(len(Z['i'])),ex.map(lambda k:(lambda: one(k))(),range(len(Z['i']))))):
        if n%50==0: print(n,v,round(time.time()-t),flush=True)
print('DONE',round(time.time()-t),flush=True)
