import io, time, requests, re, pathlib, pickle, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from astropy_healpix import HEALPix
from astropy import units as u
ROOT='unwise/neo7/catalogs/time_domain/healpix_k5/unwise-neo7-time_domain-healpix_k5.parquet/'; H='https://nasa-irsa-wise.s3.amazonaws.com/'
class RF(io.RawIOBase):
    """a file on the public bucket, read piece by piece"""
    def __init__(s,url): s.u=url; s.S=requests.Session(); s.n=int(s.S.head(url,timeout=40).headers['content-length']); s.p=0; s.nb=0
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.n+o); return s.p
    def read(s,n=-1):
        if n<0: n=s.n-s.p
        if n==0: return b''
        for k in range(4):
            try:
                r=s.S.get(s.u,headers={'Range':f'bytes={s.p}-{min(s.n,s.p+n)-1}'},timeout=90)
                if r.status_code in (200,206): break
            except Exception: time.sleep(2)
        b=r.content; s.p+=len(b); s.nb+=len(b); return b
    def readinto(s,b): d=s.read(len(b)); b[:len(d)]=d; return len(d)
def untimely(ra,de,rad=25.,cols=('flux','dflux','band','EPOCH','FORWARD','MJDMIN','MJDMAX','MJDMEAN','qf','fracflux','rchi2','flags_unwise','flags_info','primary','coadd_id')):
    """all measurements of the unTimely catalog (WISE exposures stacked by half-yearly visit) within rad arcseconds"""
    k=[int(HEALPix(nside=2**o,order='nested').lonlat_to_healpix(ra*u.deg,de*u.deg)) for o in (0,5)]; p=f'{ROOT}healpix_k0={k[0]}/healpix_k5={k[1]}/'
    r=requests.get(H,params={'list-type':'2','prefix':p,'max-keys':20},timeout=40); out=[]
    for key in re.findall(r'<Key>([^<]+)</Key>',r.text):
        P=pq.ParquetFile(RF(H+key),pre_buffer=False)
        for g in range(P.metadata.num_row_groups):
            t=P.read_row_group(g,columns=['ra','dec']); a=t['ra'].to_numpy(); d=t['dec'].to_numpy(); s=np.hypot((a-ra)*np.cos(np.radians(de)),d-de)*3600; i=np.flatnonzero(s<rad)
            if len(i)==0: continue
            t2=P.read_row_group(g,columns=list(cols)).take(pa.array(i)).to_pandas(); t2['ra']=a[i]; t2['dec']=d[i]; t2['sep']=s[i]; out.append(t2)
    return pd.concat(out,ignore_index=True) if out else None
