"""read rows of the Euclid DR1 catalogs (HATS parquet on the public S3 bucket) for a list of object_id with positions"""
import io,re,os,sys,numpy as np,pandas as pd,requests,pyarrow as pa,pyarrow.parquet as pq,concurrent.futures as cf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from pslib import s3get,s3list
EB='nasa-irsa-euclid-dr1'; BASE='contributed/dr1/hats/reformatted_catalogs/'
def ang2pix_nest(order,ra,dec):
    ns=1<<order; z=np.sin(np.radians(np.asarray(dec,float))); phi=np.radians(np.asarray(ra,float))%(2*np.pi); tt=phi/(np.pi/2); za=np.abs(z); f=np.empty(len(z),'i8'); ix=np.empty(len(z),'i8'); iy=np.empty(len(z),'i8')
    e=za<=2/3; t1=ns*(.5+tt[e]); t2=ns*z[e]*.75; jp=np.floor(t1-t2).astype('i8'); jm=np.floor(t1+t2).astype('i8'); ifp=jp>>order; ifm=jm>>order; f[e]=np.where(ifp==ifm,ifp|4,np.where(ifp<ifm,ifp,ifm+8)); ix[e]=jm&(ns-1); iy[e]=ns-(jp&(ns-1))-1
    p=~e; n=np.minimum(tt[p].astype('i8'),3); tp=tt[p]-n; tm=ns*np.sqrt(3*(1-za[p])); jp=np.minimum((tp*tm).astype('i8'),ns-1); jm=np.minimum(((1-tp)*tm).astype('i8'),ns-1); up=z[p]>=0; f[p]=np.where(up,n,n+8); ix[p]=np.where(up,ns-jm-1,jp); iy[p]=np.where(up,ns-jp-1,jm)
    r=np.zeros(len(z),'i8')
    for b in range(order): r|=((ix>>b)&1)<<(2*b); r|=((iy>>b)&1)<<(2*b+1)
    return r+(f<<(2*order))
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
_f={}
def files(name):
    if name not in _f:
        _,K,_x=s3list(EB,BASE+name+'/'); D={}
        for k,s in K:
            m=re.search(r'-hats/dataset/Norder=(\d+)/Dir=\d+/Npix=(\d+)(?:\.parquet|/)',k)
            if m and k.endswith('.parquet'): D[(int(m[1]),int(m[2]))]=(k,s)
        _f[name]=D
    return _f[name]
def rows_for(name,ids,ra,dec,cols,nt=12,verbose=False):
    D=files(name); O=sorted({o for o,_ in D}); ids=np.asarray(ids,'i8'); P={}
    for o in O:
        px=ang2pix_nest(o,ra,dec)
        for i,p in enumerate(px):
            if (o,int(p)) in D: P.setdefault((o,int(p)),[]).append(i)
    def one(kv):
        k,ii=kv; key,size=D[k]; F=pq.ParquetFile(pa.PythonFile(RF(key,size))); names=F.schema_arrow.names; c=[x for x in cols if x in names]; want=ids[ii]; md=F.metadata; j=[q for q in range(md.num_columns) if md.schema.column(q).path=='object_id'][0]; hj=[q for q in range(md.num_columns) if md.schema.column(q).path=='_healpix_29'][0]; h=ang2pix_nest(29,np.asarray(ra)[ii],np.asarray(dec)[ii]); out=[]
        for g in range(md.num_row_groups):
            st=md.row_group(g).column(hj).statistics
            if st is not None and st.has_min_max and not ((h>=st.min-(1<<18))&(h<=st.max+(1<<18))).any(): continue
            T=F.read_row_group(g,columns=['object_id']+[x for x in c if x!='object_id']); m=pa.compute.is_in(T['object_id'],pa.array(want)); T=T.filter(m)
            if T.num_rows: out.append(T.to_pandas())
        return pd.concat(out) if out else None
    with cf.ThreadPoolExecutor(nt) as ex: R=[r for r in ex.map(one,P.items()) if r is not None]
    return pd.concat(R,ignore_index=True) if R else pd.DataFrame()
