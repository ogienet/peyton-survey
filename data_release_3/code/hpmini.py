"""ang2pix and pix2ang in the nested HEALPix scheme, for the environment without healpy."""
import numpy as np, numba as nb
JR=np.array([2,2,2,2,3,3,3,3,4,4,4,4]); JP=np.array([1,3,5,7,0,2,4,6,1,3,5,7])
@nb.njit(cache=True)
def _sp(v):
    r=0
    for b in range(24): r|=((v>>b)&1)<<(2*b)
    return r
@nb.njit(cache=True)
def _cp(v):
    r=0
    for b in range(24): r|=((v>>(2*b))&1)<<b
    return r
@nb.njit(cache=True,parallel=False)
def _a2p(ns,lon,lat,out):
    for k in range(lon.size):
        z=np.sin(np.radians(lat[k])); za=abs(z); tt=(lon[k]%360.)/90.
        if za<=2/3:
            t1=ns*(.5+tt); t2=ns*z*.75; jp=int(t1-t2); jm=int(t1+t2); ifp=jp//ns; ifm=jm//ns
            f=(ifp|4) if ifp==ifm else (ifp if ifp<ifm else ifm+8)
            ix=jm&(ns-1); iy=ns-(jp&(ns-1))-1
        else:
            nt=min(3,int(tt)); tp=tt-nt; s=np.cos(np.radians(lat[k])); tmp=ns*s/np.sqrt((1+za)/3.) if za>.99 else ns*np.sqrt(3*(1-za))
            jp=min(ns-1,int(tp*tmp)); jm=min(ns-1,int((1-tp)*tmp))
            if z>=0: f=nt; ix=ns-jm-1; iy=ns-jp-1
            else: f=nt+8; ix=jp; iy=jm
        out[k]=f*ns*ns+_sp(ix)+(_sp(iy)<<1)
def ang2pix(ns,lon,lat,nest=True,lonlat=True):
    lon,lat=np.broadcast_arrays(np.asarray(lon,float),np.asarray(lat,float)); o=np.empty(lon.size,np.int64); _a2p(int(ns),lon.ravel().copy(),lat.ravel().copy(),o); return o.reshape(lon.shape) if lon.shape else int(o[0])
def pix2ang(ns,pix,nest=True,lonlat=True):
    p=np.atleast_1d(np.asarray(pix,np.int64)); lo=np.empty(p.size); la=lo.copy(); ns=int(ns)
    for k,q in enumerate(p.ravel()):
        f=int(q//(ns*ns)); r=int(q%(ns*ns)); ix=_cp(r); iy=_cp(r>>1); jr=JR[f]*ns-ix-iy-1
        if jr<ns: nr=jr; z=1-nr*nr/(3.*ns*ns); kk=0
        elif jr>3*ns: nr=4*ns-jr; z=-1+nr*nr/(3.*ns*ns); kk=0
        else: nr=ns; z=(2*ns-jr)*2/(3.*ns); kk=(jr-ns)&1
        jp=(JP[f]*nr+ix-iy+1+kk)//2
        if jp>4*ns: jp-=4*ns
        if jp<1: jp+=4*ns
        lo[k]=np.degrees((jp-(kk+1)*.5)*(np.pi/2/nr)); la[k]=np.degrees(np.arcsin(z))
    s=np.shape(pix); return (lo.reshape(s),la.reshape(s)) if s else (float(lo[0]),float(la[0]))
