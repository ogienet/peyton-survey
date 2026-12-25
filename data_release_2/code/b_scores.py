# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""Peyton Survey II, Euclid: copy Euclid's own galaxy-shape scores for every galaxy that has them"""
import sys,os,io,time,json,numpy as np,pandas as pd,pyarrow.parquet as pq,pyarrow as pa,concurrent.futures as cf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); D=os.environ.get('PEYTON_WORK','working_data')+'/euclid'; os.makedirs(D,exist_ok=True); from pslib import *
EB='nasa-irsa-euclid-dr1'; base='contributed/dr1/hats/reformatted_catalogs/mer_morphology_wide_survey/'
class RF(io.RawIOBase):
    def __init__(s,key,size): s.key=key; s.size=size; s.pos=0
    def readable(s): return True
    def seekable(s): return True
    def seek(s,o,w=0): s.pos=o if w==0 else s.pos+o if w==1 else s.size+o; return s.pos
    def tell(s): return s.pos
    def read(s,n=-1):
        if n<0: n=s.size-s.pos
        n=min(n,s.size-s.pos)
        if n<=0: return b''
        d=s3get(EB,s.key,(s.pos,s.pos+n-1)); s.pos+=len(d); return d
    def readinto(s,b): d=s.read(len(b)); b[:len(d)]=d; return len(d)
Z=['smooth_or_featured_smooth','smooth_or_featured_featured_or_disk','smooth_or_featured_artifact_star_zoom','merging_major_disturbance','merging_merger','merging_minor_disturbance','merging_none','disk_edge_on_yes','has_spiral_arms_yes','spiral_arm_count_1','bar_strong','bulge_size_dominant','bulge_size_none','how_rounded_completely','ring_yes','peculiar_yes','major_merger']
C=['object_id','ra_from_object_id','dec_from_object_id','flux_radius','asymmetry']+Z
_,K,_=s3list(EB,base); K=[k for k in K if k[0].endswith('.parquet') and '-hats/dataset/Norder' in k[0]]; print(len(K),flush=True)
def one(a):
    i,(k,s)=a; o=f'{D}/zoo/{i:04d}.parquet'
    if os.path.exists(o): return i,-1,0
    F=pq.ParquetFile(pa.PythonFile(RF(k,s))); R=[];n=0
    for g in range(F.metadata.num_row_groups):
        T=F.read_row_group(g,columns=C); n+=T.num_rows; m=pa.compute.is_valid(T['merging_major_disturbance']); T=T.filter(m); R.append(T)
    T=pa.concat_tables(R).to_pandas()
    for c in C[3:]: T[c]=T[c].astype('f4')
    T.to_parquet(o); return i,len(T),n
import pyarrow.compute
t=time.time(); tot=0;nr=0
with cf.ThreadPoolExecutor(3) as ex:
    for j,(i,m,n) in enumerate(ex.map(one,list(enumerate(K)))):
        tot+=max(m,0); nr+=n
        if j%10==0: print(j,len(K),tot,nr,round(time.time()-t),'s',flush=True)
print('DONE',tot,nr,round(time.time()-t),'s',flush=True)
