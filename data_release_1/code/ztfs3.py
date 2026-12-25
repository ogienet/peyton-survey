
"""ZTF DR23 light curves for one position, straight from the public S3 copy (HATS parquet)"""
import io,os,sys,threading,numpy as np,pyarrow.parquet as pq
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import get,s3list
H='https://ipac-irsa-ztf.s3.amazonaws.com/contributed/dr23/lc/hats/ztf_dr23_lc-hats/'
class RF(io.RawIOBase):
    def __init__(s,u,size,tail=1<<20):s.u=u;s.size=size;s.p=0;s.t0=max(0,size-tail);s.t=get(u,rng=(s.t0,size-1));s.n=0
    def seekable(s):return True
    def readable(s):return True
    def seek(s,o,w=0):s.p=o if w==0 else (s.p+o if w==1 else s.size+o);return s.p
    def tell(s):return s.p
    def read(s,n=-1):
        if n<0:n=s.size-s.p
        a,b=s.p,min(s.size,s.p+n);s.p=b
        if a>=b:return b''
        if a>=s.t0:return s.t[a-s.t0:b-s.t0]
        s.n+=b-a;return get(s.u,rng=(a,b-1),timeout=120)
_P=None;_S={};_L=threading.Lock()
def parts():
    global _P
    with _L:
        if _P is None:
            L=get(H+'partition_info.csv').decode().strip().split('\n');h=[x.strip() for x in L[0].split(',')];i,j=h.index('Norder'),h.index('Npix');_P={(int(r.split(',')[i]),int(r.split(',')[j])) for r in L[1:]}
    return _P
def ang2pix(level,ra,dec):
    from astropy_healpix import lonlat_to_healpix;import astropy.units as u
    return int(lonlat_to_healpix(ra*u.deg,dec*u.deg,2**level,order='nested'))
def openpart(o,p):
    with _L:
        if (o,p) in _S:return _S[(o,p)]
    d=f'dataset/Norder={o}/Dir={p//10000*10000}/Npix={p}'
    _,K,_=s3list('ipac-irsa-ztf','contributed/dr23/lc/hats/ztf_dr23_lc-hats/'+d)
    k=[(a,s) for a,s in K if a.endswith('.parquet')];F=[(('https://ipac-irsa-ztf.s3.amazonaws.com/'+a),s) for a,s in k]
    with _L:_S[(o,p)]=F
    return F
def lc(ra,dec,rad=1.5):
    P=parts();hit=[(o,ang2pix(o,ra,dec)) for o in range(0,12) if (o,ang2pix(o,ra,dec)) in P]
    if not hit:return None
    o,p=hit[-1];out=[]
    lo=ang2pix(13,ra,dec);rng=[]
    from astropy_healpix import HEALPix;import astropy.units as u
    h=HEALPix(nside=2**13,order='nested');T=h.cone_search_lonlat(ra*u.deg,dec*u.deg,radius=rad/3600*u.deg);R=[(int(t)<<32,(int(t)+1)<<32) for t in T]
    for u_,s in openpart(o,p):
        f=pq.ParquetFile(RF(u_,s));m=f.metadata;ix=[i for i in range(m.num_columns) if m.schema.column(i).path=='_healpix_29'][0]
        for g in range(m.num_row_groups):
            st=m.row_group(g).column(ix).statistics
            if st is not None and not any(a<=st.max and b>st.min for a,b in R):continue
            t=f.read_row_group(g,columns=['_healpix_29','objectid','filterid','objra','objdec']);hp=t['_healpix_29'].to_numpy();q=np.zeros(len(hp),bool)
            for a,b in R:q|=(hp>=a)&(hp<b)
            x=np.flatnonzero(q)
            if not len(x):continue
            r_=t['objra'].to_numpy()[x];d_=t['objdec'].to_numpy()[x];sep=np.hypot((r_-ra)*np.cos(np.radians(dec)),d_-dec)*3600;x=x[sep<rad]
            if not len(x):continue
            L=f.read_row_group(g,columns=['lightcurve']).column('lightcurve').combine_chunks()
            for i in x:
                v=L[int(i)].as_py()
                if isinstance(v,dict):mj,mg,me,cf=v['hmjd'],v['mag'],v['magerr'],v['catflags']
                else:mj=[a['hmjd'] for a in v];mg=[a['mag'] for a in v];me=[a['magerr'] for a in v];cf=[a['catflags'] for a in v]
                a=np.array([mj,mg,me,cf],'f8').T;a=a[a[:,3]<32768];out.append((int(t['filterid'][int(i)].as_py()),int(t['objectid'][int(i)].as_py()),a[:,:3]))
    return out
