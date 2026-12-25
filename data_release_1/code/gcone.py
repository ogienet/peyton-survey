
"""Cone searches on ANY Gaia DR4 table straight from the bulk parquet store (no archive queue): only the needed pages are read."""
import struct,io,os,sys,threading,bisect,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import get
from gbulk import _st,_dz,_rle
H='https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/'
TY={1:'<i4',2:'<i8',4:'<f4',5:'<f8'}
def _bytearr(raw,n):
    out=[];p=0
    for _ in range(n):
        L=struct.unpack('<I',raw[p:p+4])[0];out.append(raw[p+4:p+4+L]);p+=4+L
    return np.array(out,dtype=object)
class PF:
    def __init__(s,key,size):
        s.u=H+key;b=get(s.u,rng=(max(0,size-300000),size-1));n=struct.unpack('<I',b[-8:-4])[0]
        if n+8>len(b):b=get(s.u,rng=(size-n-8,size-1))
        m,_=_st(b,len(b)-8-n);s.sch={e[4].decode():(e.get(1),e.get(3,0)) for e in m[2][1:]};s.rg=[];s.c={};s.lock=threading.Lock()
        for g in m[4]:
            C={}
            for c in g[1]:
                md=c[3];C[b'.'.join(md[3]).decode()]=dict(oi=(c.get(4),c.get(5)),ci=(c.get(6),c.get(7)),data=md[9],dic=md.get(11),stats=md.get(12,{}))
            st=C['source_id']['stats'];mn=st.get(6,st.get(2));mx=st.get(5,st.get(1));s.rg.append((struct.unpack('<q',mn)[0],struct.unpack('<q',mx)[0],C,g[3]))
        s.min=s.rg[0][0];s.max=s.rg[-1][1]
    def _memo(s,k,f):
        with s.lock:
            if k in s.c:return s.c[k]
        v=f()
        with s.lock:s.c[k]=v
        return v
    def oi(s,g,col):
        def f():
            a,n=s.rg[g][2][col]['oi'];d,_=_st(get(s.u,rng=(a,a+n-1)),0);return [(x[1],x[2],x[3]) for x in d[1]]
        return s._memo(('o',g,col),f)
    def ci(s,g):
        def f():
            a,n=s.rg[g][2]['source_id']['ci'];d,_=_st(get(s.u,rng=(a,a+n-1)),0);return [struct.unpack('<q',v)[0] for v in d[2]],[struct.unpack('<q',v)[0] for v in d[3]]
        return s._memo(('c',g),f)
    def dic(s,g,col):
        def f():
            a=s.rg[g][2][col]['dic'];b=get(s.u,rng=(a,a+400000));h,p=_st(b,0)
            if p+h[3]>len(b):b=get(s.u,rng=(a,a+p+h[3]))
            raw=_dz(b[p:p+h[3]],h[2]);n=h[7][1];t=s.sch[col][0]
            return _bytearr(raw,n) if t==6 else np.frombuffer(raw,TY[t],n)
        return s._memo(('d',g,col),f)
    def pages(s,g,col,i,j):
        P=s.oi(g,col)[i:j];o0=P[0][0];buf=get(s.u,rng=(o0,P[-1][0]+P[-1][1]-1));out=[];t,rep=s.sch[col]
        for a,z,_ in P:
            b=buf[a-o0:a-o0+z];h,p=_st(b,0);n=h[5][1];raw=_dz(b[p:p+h[3]],h[2]);q=0;de=None
            if rep==1:
                L=struct.unpack('<I',raw[:4])[0];de=_rle(raw[4:4+L],1,n);q=4+L
            k=n if de is None else int(de.sum());enc=h[5][2]
            if k==0:v=np.empty(0,'f8')
            elif enc in(2,8):v=s.dic(g,col)[_rle(raw[q+1:],raw[q],k)]
            elif t==0:v=np.unpackbits(np.frombuffer(raw[q:],'u1'),bitorder='little')[:k].astype(bool)
            elif t==6:v=_bytearr(raw[q:],k)
            else:v=np.frombuffer(raw,TY[t],k,q)
            if de is not None and k<n:
                if t==6:o=np.full(n,b'',dtype=object)
                elif t==0:o=np.zeros(n,bool)
                else:o=np.full(n,np.nan,'f8' if t!=4 else 'f4')
                if k:o[de==1]=v
                v=o
            out.append(v)
        return np.concatenate(out),P[0][2]
    def rows(s,ranges,cols):
        """all rows with source_id in any [lo,hi) range"""
        res={c:[] for c in cols}
        for g,(mn,mx,C,nr) in enumerate(s.rg):
            for lo,hi in ranges:
                if hi<=mn or lo>mx:continue
                a,b=s.ci(g);i=bisect.bisect_left(b,lo);j=bisect.bisect_left(a,hi)
                if i>=j:continue
                ids,r0=s.pages(g,'source_id',i,j);k0=int(np.searchsorted(ids,lo));k1=int(np.searchsorted(ids,hi))
                if k0>=k1:continue
                R0,R1=r0+k0,r0+k1
                for c in cols:
                    if c=='source_id':res[c].append(ids[k0:k1]);continue
                    fr=[x[2] for x in s.oi(g,c)];p=bisect.bisect_right(fr,R0)-1;q=bisect.bisect_left(fr,R1);v,f0=s.pages(g,c,p,q);res[c].append(v[R0-f0:R1-f0])
        return {c:(np.concatenate(v) if v else np.empty(0)) for c,v in res.items()}
class Table:
    def __init__(s,path):
        s.path=path;s.reg={};s.files={};s.lock=threading.Lock()
        for l in get(H+path+'/_data_file_sizes.txt').decode().split('\n'):
            w=l.replace(',',' ').split()
            f=[x for x in w if x.endswith('.parquet')];z=[x for x in w if x.isdigit()]
            if not f:continue
            f=f[0];f=f[f.index('region='):];s.reg.setdefault(f.split('/')[0][7:],[]).append((path+'/data/'+f,int(z[0]) if z else None))
        for r in s.reg:s.reg[r].sort()
    def region(s,hp12):
        p='0123456789AB'[hp12>>24]+''.join(str((hp12>>(2*k))&3) for k in range(11,-1,-1))
        for n in range(len(p),0,-1):
            if p[:n] in s.reg:return p[:n]
    def pf(s,k,z):
        with s.lock:
            if k in s.files:return s.files[k]
        F=PF(k,z)
        with s.lock:s.files[k]=F
        return F
    def query(s,ranges,cols):
        """ranges: list of (lo,hi) source_id ranges"""
        by={}
        for lo,hi in ranges:
            a,b=lo>>35,(hi-1)>>35;ra,rb=s.region(a),s.region(b);rs={ra,rb}-{None}
            if ra!=rb:
                st=max(1,(b-a)//64)
                for h in range(a,b+1,st):rs.add(s.region(h))
            for r in rs-{None}:by.setdefault(r,[]).append((lo,hi))
        out=[]
        for r,R in by.items():
            for k,z in s.reg[r]:
                F=s.pf(k,z)
                if any(lo<=F.max and hi>F.min for lo,hi in R):out.append(F.rows(R,cols))
        if not out:return {c:np.empty(0) for c in cols}
        return {c:np.concatenate([o[c] for o in out]) for c in cols}
def cone_ranges(ra,dec,rad,level=9):
    from astropy_healpix import HEALPix;import astropy.units as u
    h=HEALPix(nside=2**level,order='nested');t=np.sort(np.atleast_1d(h.cone_search_lonlat(ra*u.deg,dec*u.deg,radius=rad*u.deg)));sh=59-2*level
    R=[];
    for p in t:
        lo,hi=int(p)<<sh,(int(p)+1)<<sh
        if R and R[-1][1]==lo:R[-1][1]=hi
        else:R.append([lo,hi])
    return [tuple(r) for r in R]
