"""Peyton Survey II: fit an ellipse to the bright ridge of a ring in a Euclid VIS stamp, after the round light of the core has been taken out.
The core's light is the 30th percentile of the pixels at each distance from the core, forced to fall outward, so that a ring around the core or beside it stays.
The ellipse (center, long half-axis a, axis ratio q, angle) is the one whose ridge stands out most, in the middle of all directions,
over the light just inside (0.62 a) and just outside (1.45 a)."""
import numpy as np,cv2
from numba import njit
NA=60; TH=np.arange(NA)*2*np.pi/NA; CT,ST=np.cos(TH),np.sin(TH)
def clean(vis):
    a=np.nan_to_num(vis.astype('f4')); e=np.concatenate([a[:8].ravel(),a[-8:].ravel(),a[:,:8].ravel(),a[:,-8:].ravel()]); e=e[e!=0]; b=np.percentile(e,35) if e.size else 0.; return np.where(a!=0,a-b,0).astype('f4')
def decore(a,x,y):
    n=a.shape[0]; yy,xx=np.mgrid[:n,:n]; r=np.hypot(xx-x,yy-y); k=r.astype(int); m=int(min(k.max(),1.2*n)); o=np.argsort(k.ravel(),kind='stable'); v=a.ravel()[o]; c=np.searchsorted(k.ravel()[o],np.arange(m+2)); B=np.array([np.percentile(v[c[j]:c[j+1]],30) if c[j+1]>c[j] else 0. for j in range(m+1)]); B=np.convolve(np.r_[B[:1],B,B[-1:]],[.25,.5,.25],'valid'); B=np.maximum(np.minimum.accumulate(B),0); return a-np.interp(r,np.arange(m+1)+.5,B).astype('f4')
def decore_e(a,x,y,q,pa):
    """the same with elliptical zones of axis ratio q and angle pa"""
    n=a.shape[0]; yy,xx=np.mgrid[:n,:n]; c,z=np.cos(pa),np.sin(pa); u=(xx-x)*c+(yy-y)*z; v=(-(xx-x)*z+(yy-y)*c)/q; r=np.hypot(u,v)*np.sqrt(q); k=r.astype(int); m=int(min(k.max(),1.3*n)); o=np.argsort(k.ravel(),kind='stable'); w=a.ravel()[o]; j_=np.searchsorted(k.ravel()[o],np.arange(m+2)); B=np.array([np.percentile(w[j_[j]:j_[j+1]],30) if j_[j+1]>j_[j] else 0. for j in range(m+1)]); B=np.convolve(np.r_[B[:1],B,B[-1:]],[.25,.5,.25],'valid'); B=np.maximum(np.minimum.accumulate(B),0); return a-np.interp(r,np.arange(m+1)+.5,B).astype('f4')
def prep(vis,core=None,sm=1.2):
    a=clean(vis); d=(a[1:]-a[:-1]).ravel(); d=d[d!=0]; sd=1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(2)
    if core is not None: a=decore(a,*core) if len(core)==2 else decore_e(a,*core)
    return cv2.GaussianBlur(a,(0,0),sm),float(sd/(2*np.sqrt(np.pi)*sm))
@njit(fastmath=True,cache=True)
def _s(L,x,y):
    n=L.shape[0]; x=min(max(x,0.),n-1.001); y=min(max(y,0.),n-1.001); i=int(x); j=int(y); fx=x-i; fy=y-j; return L[j,i]*(1-fx)*(1-fy)+L[j,i+1]*fx*(1-fy)+L[j+1,i]*(1-fx)*fy+L[j+1,i+1]*fx*fy
@njit(fastmath=True,cache=True)
def score(L,P,CT,ST,ri=.62,ro=1.45):
    m=P.shape[0]; N=CT.shape[0]; out=np.empty(m); b=np.empty(N); k1,k2,k3=int(.05*N),int(.35*N),int(.75*N)
    for j in range(m):
        xc,yc,a,q,pa=P[j,0],P[j,1],P[j,2],P[j,3],P[j,4]; c=np.cos(pa); s=np.sin(pa)
        for k in range(N):
            u=a*CT[k]; v=a*q*ST[k]; X=u*c-v*s; Y=u*s+v*c; r=_s(L,xc+X,yc+Y); b[k]=min(r-_s(L,xc+ri*X,yc+ri*Y),r-_s(L,xc+ro*X,yc+ro*Y))
        b.sort(); out[j]=.5*b[k1:k2].mean()+.5*b[k2:k3].mean()-.5*max(0.,.5-q)
    return out
def samp(L,x,y):
    n=L.shape[0]; x=np.clip(x,0,n-1.001); y=np.clip(y,0,n-1.001); i=x.astype('i4'); j=y.astype('i4'); fx=x-i; fy=y-j; return L[j,i]*(1-fx)*(1-fy)+L[j,i+1]*fx*(1-fy)+L[j+1,i]*(1-fx)*fy+L[j+1,i+1]*fx*fy
def ell(xc,yc,a,q,pa,r):
    c,s=np.cos(pa),np.sin(pa); u=a*r*CT; v=a*q*r*ST; return xc+u*c-v*s,yc+u*s+v*c
def fit(g,ns,x,y,a0,lo=.6,hi=2.4,seed=0,pen=.25,fr=.45):
    """g: smoothed picture without the core; x,y,a0: where the first look saw the ring"""
    h=g.shape[0]//2; L=np.arcsinh(g/(4*ns)).astype('f8'); amax=min(hi*a0,1.0*h); amin=max(3.5,lo*a0); A=np.geomspace(amin,max(amax,amin*1.3),max(5,int(np.ceil(np.log(max(amax,amin*1.3)/amin)/.13)))); P=[]
    for a in A:
        st=max(1.5,.2*a); m=int(np.ceil(.95*max(a,a0)/st)); o=np.arange(-m,m+1)*st; ox,oy=np.meshgrid(o,o); ok=np.hypot(ox,oy)<=.95*max(a,a0); ox,oy=ox[ok],oy[ok]
        for q,pas in ((1.,(0.,)),(.8,np.arange(6)*np.pi/6),(.6,np.arange(8)*np.pi/8),(.42,np.arange(10)*np.pi/10)):
            if a*q<2.6: continue
            for pa in pas: P.append(np.column_stack([x+ox,y+oy,np.full(len(ox),a),np.full(len(ox),q),np.full(len(ox),pa)]))
    P=np.concatenate(P); S=score(L,P,CT,ST); d=np.hypot(P[:,0]-x,P[:,1]-y); S=S-pen*np.maximum(0,d/np.maximum(P[:,2],a0)-fr); o=np.argsort(-S)[:4000]; used=[]
    for i in o:
        if all(np.hypot(P[i,0]-P[j,0],P[i,1]-P[j,1])>.35*P[j,2] or abs(np.log(P[i,2]/P[j,2]))>.3 for j in used):
            used.append(i)
            if len(used)==5: break
    rng=np.random.default_rng(seed); out=[]
    for i in used:
        p=P[i].copy(); s=S[i]; w=np.array([.18*p[2],.18*p[2],.14*p[2],.14,.3])
        for it in range(28):
            T=p+rng.normal(size=(260,5))*w; T[:,2]=np.clip(T[:,2],2.5,1.05*h); T[:,3]=np.clip(T[:,3],.22,1.); d=np.hypot(T[:,0]-x,T[:,1]-y); sc=score(L,T,CT,ST)-pen*np.maximum(0,d/np.maximum(T[:,2],a0)-fr); j=sc.argmax()
            if sc[j]>s: s=sc[j]; p=T[j]
            else: w=w*.72
        out.append((float(s),[float(v) for v in p]))
    out.sort(key=lambda t:-t[0]); return out
def measure(g,ns,p):
    """ridge radius (in units of a), share of 60 directions in which the ring stands 2.5 noise units above a straight line between the light at 0.7 and at 1.35 ring radii and above the outside, contrast"""
    rr=np.arange(.4,1.8,.03); P=np.array([samp(g,*ell(*p,r)) for r in rr]); m=np.median(P,1); k=(rr>.82)&(rr<1.2); rk=rr[k][m[k].argmax()]; f=lambda r:np.array([samp(g,*ell(*p,z*rk)) for z in (r-.03,r,r+.03)]).mean(0); I,O=f(.68),f(1.36); z=np.arange(.86,1.15,.03); Q=np.array([samp(g,*ell(*p,t*rk)) for t in z]); j=Q.argmax(0); R=Q.max(0); e=R-(I+(O-I)*(z[j]-.68)/.68); ok=(e>2.5*ns)&(R>O+2.5*ns); return dict(ridge=float(rk),closed=float(ok.mean()),hole=float(1-np.median(I)/np.median(R)) if np.median(R)>0 else np.nan,edge=float(1-np.median(O)/np.median(R)) if np.median(R)>0 else np.nan,sn=float(np.median(R)/ns),ring=float(np.median(R)))
