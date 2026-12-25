
import os,sys,re,struct,io,numpy as np, lz4.block, yaml
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import *
B='stpubdata'
def _decomp(b,comp,size):
    if comp==b'\0\0\0\0': return b[:size]
    if comp==b'lz4\0':
        out=[];i=0
        while i<len(b) and sum(map(len,out[-1:]))>=0:
            if i+4>len(b): break
            n=struct.unpack('>I',b[i:i+4])[0]; i+=4
            if n==0: break
            out.append(lz4.block.decompress(b[i:i+n])); i+=n
            if sum(len(o) for o in out)>=size: break
        return b''.join(out)[:size]
    if comp==b'zlib':
        import zlib; return zlib.decompress(b)
    raise ValueError(comp)
def head(key,n=700000):
    h=s3get(B,key,(0,n-1)); i=h.find(b'\n...')
    while i<0:
        n*=3; h=s3get(B,key,(0,n-1)); i=h.find(b'\n...')
        if n>3e7: raise ValueError('no yaml end')
    return h,i
def wcs_from(y):
    g=lambda k,m=1:[float(v) for v in re.findall(k+r':\s*!core/ndarray-[\d.]+\s*\n?\s*data: \[([^\]]+)\]',y)[-1].split(',')]
    out={}
    for k in ('cdelt','crval','crpix'):
        m=re.findall(r'\b'+k+r': !core/ndarray-[\d.]+\s+data: \[([^\]]+)\]',y)
        out[k]=[float(v) for v in m[-1].split(',')] if m else None
    if out['crpix'] is None:
        m=re.findall(r'offset: (-?[\d.e+-]+)',y); out['offsets']=[float(v) for v in m]
    return out
def block(key,h,i,k=0):
    """k-th binary block; h holds the file's first bytes, i is the end of the YAML"""
    p=h.find(b'\xd3BLK',i); off=p; j=0
    while True:
        if off+60<=len(h): hh=h[off:off+60]
        else: hh=s3get(B,key,(off,off+59))
        if hh[:4]!=b'\xd3BLK': raise ValueError('block magic')
        hs=struct.unpack('>H',hh[4:6])[0]; comp=hh[10:14]; al,us,ds=struct.unpack('>QQQ',hh[14:38]); st=off+6+hs
        if j==k:
            b=h[st:st+us] if st<len(h) else b''
            if len(b)<us: b=b+s3get(B,key,(st+len(b),st+us-1))
            return _decomp(b,comp,ds),(comp,us,ds)
        off=st+al; j+=1
def load(key,name='data'):
    h,i=head(key); y=h[:i].decode(errors='replace')
    m=re.search(r'\n  '+name+r': !core/ndarray-[\d.]+\n    source: (\d+)',y) or re.search(r'\b'+name+r': !core/ndarray-[\d.]+\s+source: (\d+)\s+datatype: float32\s+byteorder: little\s+shape: \[5000, 5000\]',y)
    if not m: raise ValueError('no '+name)
    b,info=block(key,h,i,int(m.group(1)))
    a=np.frombuffer(b,'<f4').reshape(5000,5000); return a,y,info
