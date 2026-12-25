
"""Read single stars from Gaia DR4's bulk epoch-photometry parquet files with HTTP range requests (page index)."""
import struct,io,os,sys,threading,numpy as np,bisect,pyarrow as pa
_C=threading.local()
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import get
HB='https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/Photometry/EpochPhotometry/data/'
# --- thrift compact protocol -> dict by field id
def _vi(b,p):
    r=0;s=0
    while True:
        x=b[p];p+=1;r|=(x&127)<<s
        if x<128:return r,p
        s+=7
def _zz(n):return (n>>1)^-(n&1)
def _val(b,p,t):
    if t in(1,2):return t==1,p
    if t==3:return struct.unpack('b',b[p:p+1])[0],p+1
    if t in(4,5,6):
        v,p=_vi(b,p);return _zz(v),p
    if t==7:return struct.unpack('<d',b[p:p+8])[0],p+8
    if t==8:
        n,p=_vi(b,p);return bytes(b[p:p+n]),p+n
    if t in(9,10):
        h=b[p];p+=1;n=h>>4;et=h&15
        if n==15:n,p=_vi(b,p)
        out=[]
        for _ in range(n):
            if et in(1,2):v=b[p]==1;p+=1
            else:v,p=_val(b,p,et)
            out.append(v)
        return out,p
    if t==12:return _st(b,p)
    if t==11:
        n,p=_vi(b,p);out={}
        if n:
            kt=b[p]>>4;vt=b[p]&15;p+=1
            for _ in range(n):
                k,p=_val(b,p,kt);v,p=_val(b,p,vt);out[k]=v
        return out,p
    raise ValueError(t)
def _st(b,p):
    d={};f=0
    while True:
        h=b[p];p+=1
        if h==0:return d,p
        t=h&15;dl=h>>4
        if dl:f+=dl
        else:
            v,p=_vi(b,p);f=_zz(v)
        d[f],p=_val(b,p,t)
class File:
    def __init__(s,name,size):
        s.name=name;s.u=HB+name;b=get(s.u,rng=(max(0,size-40000),size-1));n=struct.unpack('<I',b[-8:-4])[0]
        if n+8>len(b):b=get(s.u,rng=(size-n-8,size-1))
        m,_=_st(b,len(b)-8-n);s.rg=[]
        for g in m[4]:
            C={}
            for c in g[1]:
                md=c[3];nm=b'.'.join(md[3]).decode();C[nm]=dict(oi=(c.get(4),c.get(5)),data=md[9],dict=md.get(11),tot=md[7],stats=md.get(12,{}),nv=md[5])
            st=C['source_id']['stats'];mn=st.get(6,st.get(2));mx=st.get(5,st.get(1))
            s.rg.append((struct.unpack('<q',mn)[0],struct.unpack('<q',mx)[0],C,g[3]))
        s.min=s.rg[0][0];s.max=s.rg[-1][1];s.sid={}
def _dz(b,n):
    if not hasattr(_C,'z'):_C.z=pa.Codec('zstd')
    return _C.z.decompress(b,decompressed_size=n,asbytes=True) if n else b''
def _rle(b,bw,n):
    out=np.empty(n,'i8');i=0;p=0;w=(bw+7)//8
    while i<n:
        h,p=_vi(b,p)
        if h&1:
            k=(h>>1)*8;nb=(h>>1)*bw;bits=np.unpackbits(np.frombuffer(b[p:p+nb],'u1'),bitorder='little');p+=nb
            v=bits.reshape(-1,bw)@(1<<np.arange(bw)) if bw else np.zeros(k,'i8');q=min(k,n-i);out[i:i+q]=v[:q];i+=q
        else:
            k=h>>1;v=int.from_bytes(b[p:p+w],'little') if w else 0;p+=w;q=min(k,n-i);out[i:i+q]=v;i+=q
    return out
_T={'g_obs_time':'<f8','transit_proc_flags':'<i8','transit_id':'<i8'}
def _page(b,dt,dic=None):
    h,p=_st(b,0);n=h[5][1];raw=_dz(b[p:p+h[3]],h[2]);q=0
    L=struct.unpack('<I',raw[:4])[0];de=_rle(raw[4:4+L],1,n);q=4+L;k=int(de.sum())
    enc=h[5][2]
    if enc in(2,8):
        bw=raw[q];idx=_rle(raw[q+1:],bw,k);v=dic[idx]
    else:v=np.frombuffer(raw,dt,k,q)
    if k==n:return v
    o=np.full(n,np.nan) if v.dtype.kind=='f' else np.full(n,-1,'i8');o[de==1]=v;return o
def _page_req(b,dt):  # required column (no definition levels)
    h,p=_st(b,0);raw=_dz(b[p:p+h[3]],h[2]);return np.frombuffer(raw,dt,h[5][1])
def _sidcol(F,g):
    """run-length list of source_ids in a row group: (ids, first rows)"""
    if g in F.sid:return F.sid[g]
    mn,mx,C,nr=F.rg[g];c=C['source_id'];a=c['dict'] or c['data'];b=get(F.u,rng=(a,a+c['tot']-1));p=0;dic=None;out=[]
    while p<len(b):
        h,q=_st(b,p);raw=_dz(b[q:q+h[3]],h[2]);p=q+h[3]
        if h[1]==2:dic=np.frombuffer(raw,'<i8');continue
        n=h[5][1];o=0
        if len(raw)>4:
            L=struct.unpack('<I',raw[:4])[0]
            # optional column if a plausible def-level block is present
            try:
                de=_rle(raw[4:4+L],1,n) if 0<L<len(raw) else None
                if de is not None and set(np.unique(de))<={1}:o=4+L
            except Exception:o=0
        if h[5][2] in(2,8):bw=raw[o];out.append(dic[_rle(raw[o+1:],bw,n)])
        else:out.append(np.frombuffer(raw,'<i8',n,o))
    s=np.concatenate(out);i=np.flatnonzero(np.r_[True,s[1:]!=s[:-1]]);F.sid[g]=(s[i],np.r_[i,len(s)]);return F.sid[g]
def _oi(F,g,col):
    k=('oi',g,col)
    if k not in F.sid:
        a,n=F.rg[g][2][col]['oi'];d,_=_st(get(F.u,rng=(a,a+n-1)),0);F.sid[k]=[(x[1],x[2],x[3]) for x in d[1]]
    return F.sid[k]
COLS=('g_obs_time','g_flux','g_flux_error','bp_flux','bp_flux_error','rp_flux','rp_flux_error')
def star(F,sid,cols=COLS):
    for g,(mn,mx,C,nr) in enumerate(F.rg):
        if not mn<=sid<=mx:continue
        ids,st=_sidcol(F,g);j=np.searchsorted(ids,sid)
        if j>=len(ids) or ids[j]!=sid:continue
        a,b=int(st[j]),int(st[j+1]);R={}
        for c in cols:
            P=_oi(F,g,c);fr=[x[2] for x in P];i=bisect.bisect_right(fr,a)-1;k=bisect.bisect_left(fr,b);v=[]
            o0=P[i][0];o1=P[k-1][0]+P[k-1][1];buf=get(F.u,rng=(o0,o1-1))
            for x in P[i:k]:v.append(_page(buf[x[0]-o0:x[0]-o0+x[1]],_T.get(c,'<f4')))
            v=np.concatenate(v);R[c]=v[a-fr[i]:b-fr[i]]
        return R
    return None
class Store:
    def __init__(s,listing):
        s.reg={};s.cache={};s.lock=threading.Lock()
        for l in open(listing):
            f,z=l.split();s.reg.setdefault(f.split('/')[0][7:],[]).append((f,int(z)))
        for r in s.reg:s.reg[r].sort()
    def region(s,sid):
        hp=int(sid)>>35;p='0123456789AB'[hp>>24]+''.join(str((hp>>(2*k))&3) for k in range(11,-1,-1))
        for n in range(len(p),0,-1):
            if p[:n] in s.reg:return p[:n]
        return None
    def file(s,f,z):
        with s.lock:
            if f in s.cache:return s.cache[f]
        F=File(f,z)
        with s.lock:
            s.cache[f]=F
            while len(s.cache)>260:s.cache.pop(next(iter(s.cache)))
        return F
    def find(s,sid):
        r=s.region(sid)
        if r is None:return None
        L=s.reg[r];lo,hi=0,len(L)-1
        while lo<=hi:
            m=(lo+hi)//2;F=s.file(*L[m])
            if sid<F.min:hi=m-1
            elif sid>F.max:lo=m+1
            else:return F
        return None
    def get(s,sid,cols=COLS):
        F=s.find(int(sid));return None if F is None else star(F,int(sid),cols)
