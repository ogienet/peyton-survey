"""Another survey's map around a place: compact sources masked, averaged to the 51.5 arcsec pixels of my LOFAR map."""
import numpy as np, healpy as hp, hips, rlib; from scipy import ndimage as nd; from concurrent.futures import ThreadPoolExecutor
class Sparse:
    def __init__(s,D,order): s.D=D; s.k=4**(12-order)
    def __getitem__(s,p):
        p=np.asarray(p); t=p//s.k; r=np.zeros(p.shape,np.float64)
        for n in np.unique(t):
            if int(n) in s.D: j=t==n; r[j]=s.D[int(n)][p[j]%s.k]
        return r
def grab(sv,order,cen,rad,grow=2,k5=5.,workers=5):
    t=hp.query_disc(2**order,hp.ang2vec(*cen,lonlat=True),np.radians(rad),nest=True,inclusive=True); VV,WW={},{}; sig=[]
    def one(n):
        a=hips.tile(sv,order,int(n)); hips.MEM.pop((sv,order,int(n),'fits'),None)
        if a is None: return n,None,None
        ok=np.isfinite(a)&(a!=0)
        if ok.mean()<.05: return n,None,None
        x=np.where(ok,a,0).astype(np.float64); q=np.percentile(x[ok],[16,50]); sg=q[1]-q[0]; sig.append(sg); m=nd.binary_dilation(x-q[1]>k5*sg,iterations=grow); g=ok&~m; z=np.clip(x,q[1]-4*sg,q[1]+4*sg)*g; b=int(np.log2(a.shape[0])); si=rlib.sub_index(b).ravel(); d=order+b-12
        if d>=0: f=4**d; u=np.empty(a.size); u[si]=z.ravel(); w=np.empty(a.size); w[si]=g.ravel(); return n,u.reshape(-1,f).sum(1),w.reshape(-1,f).sum(1)
        f=4**(-d); u=np.empty(a.size); u[si]=z.ravel(); w=np.empty(a.size); w[si]=g.ravel(); return n,np.repeat(u,f),np.repeat(w,f)
    with ThreadPoolExecutor(workers) as ex:
        for n,a,b in ex.map(one,t):
            if a is not None: VV[int(n)]=a; WW[int(n)]=b
    return Sparse(VV,order),Sparse(WW,order),len(VV),len(t),float(np.median(sig)) if sig else np.nan
