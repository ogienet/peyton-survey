"""Peyton Survey II: fit an ellipse to the bright ridge of a ring in a Euclid VIS stamp.
The ellipse (center, long half-axis a, axis ratio q, angle) is the one whose ridge stands out most, in the middle of all directions,
over the light just inside (0.62 a) and just outside (1.45 a)."""
import numpy as np,cv2
MODE=["min"]
NA=60; TH=np.arange(NA)*2*np.pi/NA; CT,ST_=np.cos(TH),np.sin(TH)
def prep(vis,sm=1.2):
    a=np.nan_to_num(vis.astype('f4')); e=np.concatenate([a[:8].ravel(),a[-8:].ravel(),a[:,:8].ravel(),a[:,-8:].ravel()]); e=e[e!=0]; b=np.percentile(e,35) if e.size else 0.
    d=(a[1:]-a[:-1]).ravel(); d=d[d!=0]; sd=1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(2); g=cv2.GaussianBlur(a-b,(0,0),sm); ns=sd/(2*np.sqrt(np.pi)*sm); return g,float(ns)
def samp(L,x,y):
    n=L.shape[0]; x=np.clip(x,0,n-1.001); y=np.clip(y,0,n-1.001); i=x.astype('i4'); j=y.astype('i4'); fx=x-i; fy=y-j; return L[j,i]*(1-fx)*(1-fy)+L[j,i+1]*fx*(1-fy)+L[j+1,i]*(1-fx)*fy+L[j+1,i+1]*fx*fy
def ell(xc,yc,a,q,pa,r):
    c,s=np.cos(pa),np.sin(pa); u=a*r*CT; v=a*q*r*ST_; return xc+u*c-v*s,yc+u*s+v*c
def score(L,xc,yc,a,q,pa,ri=None,ro=None):
    ri=(.62 if MODE[0]=='min' else .76) if ri is None else ri; ro=(1.45 if MODE[0]=='min' else 1.27) if ro is None else ro
    """L: stretched picture; all inputs arrays of the same length m"""
    c,s=np.cos(pa)[:,None],np.sin(pa)[:,None]; U=a[:,None]*CT; V=(a*q)[:,None]*ST_; X=U*c-V*s; Y=U*s+V*c; x0,y0=xc[:,None],yc[:,None]
    R=samp(L,x0+X,y0+Y); I=samp(L,x0+ri*X,y0+ri*Y); O=samp(L,x0+ro*X,y0+ro*Y); D=np.minimum(R-I,R-O) if MODE[0]=='min' else R-np.maximum(.5*(I+O),O); D.sort(1); k=NA
    return .5*D[:,int(.05*k):int(.35*k)].mean(1)+.5*D[:,int(.35*k):int(.75*k)].mean(1)-.5*np.maximum(0,.5-q)
def fit(vis,x=None,y=None,a0=None,amin=3.5,amax=None,seed=0):
    pen,fr=(.12,.7) if a0 is None else (.6,.3)
    g,ns=prep(vis); h=g.shape[0]//2; L=np.arcsinh(g/(4*ns)); amax=amax or .82*h; x=h if x is None else x; y=h if y is None else y
    A=np.geomspace(amin,amax,17) if a0 is None else a0*np.array([.75,.87,1.,1.15,1.33]); P=[]
    for a in A:
        st=max(1.5,.22*a); m=int(np.ceil((1.05*a if a0 is None else .45*a)/st)); o=np.arange(-m,m+1)*st; ox,oy=np.meshgrid(o,o); ok=np.hypot(ox,oy)<=1.1*a; ox,oy=ox[ok],oy[ok]
        for q,pas in ((1.,(0.,)),(.75,np.arange(6)*np.pi/6),(.5,np.arange(8)*np.pi/8),(.33,np.arange(10)*np.pi/10)):
            if a*q<2.6: continue
            for pa in pas: P.append(np.column_stack([x+ox,y+oy,np.full(len(ox),a),np.full(len(ox),q),np.full(len(ox),pa)]))
    P=np.concatenate(P); S=np.concatenate([score(L,*P[i:i+20000].T) for i in range(0,len(P),20000)])
    # prefer rings around the galaxy that was picked, not a neighbour
    d=np.hypot(P[:,0]-x,P[:,1]-y); S=S-pen*np.maximum(0,d/P[:,2]-fr)-.004*np.maximum(0,d-10)
    o=np.argsort(-S)[:4000]; best=[]; used=[]
    for i in o:
        if all(np.hypot(P[i,0]-P[j,0],P[i,1]-P[j,1])>.35*P[j,2] or abs(np.log(P[i,2]/P[j,2]))>.3 for j in used):
            used.append(i)
            if len(used)==4: break
    rng=np.random.default_rng(seed); out=[]
    for i in used:
        p=P[i].copy(); s=S[i]; w=np.array([.18*p[2],.18*p[2],.14*p[2],.14,.3])
        for it in range(26):
            T=p+rng.normal(size=(260,5))*w; T[:,2]=np.clip(T[:,2],2.5,amax*1.05); T[:,3]=np.clip(T[:,3],.22,1.); d=np.hypot(T[:,0]-x,T[:,1]-y); sc=score(L,*T.T)-pen*np.maximum(0,d/T[:,2]-fr)-.004*np.maximum(0,d-10); j=sc.argmax()
            if sc[j]>s: s=sc[j]; p=T[j]
            else: w=w*.72
        out.append((float(s),p))
    out.sort(key=lambda t:-t[0]); return out,g,ns
def profile(g,p,rr=np.arange(0,2.51,.05)):
    m=[];lo=[];hi=[]
    for r in rr: x,y=ell(*p,r); v=samp(g,x,y); m.append(np.median(v)); lo.append(np.percentile(v,20)); hi.append(np.percentile(v,80))
    return rr,np.array(m),np.array(lo),np.array(hi)
def measure(g,ns,p):
    rr,m,lo,hi=profile(g,p); k=(rr>.8)&(rr<1.25); rk=rr[k][m[k].argmax()]; Ir=m[k].max(); inn=(rr>=.15)&(rr<rk); j=np.flatnonzero(inn)[m[inn].argmin()]; Ii=m[j]; ou=rr>=1.4; Io=m[ou&(rr<=1.8)].mean()
    x,y=ell(*p,rk); R=samp(g,x,y); x,y=ell(*p,rr[j]); I=samp(g,x,y); x,y=ell(*p,1.5); O=samp(g,x,y); cl=((R>I+2*ns)&(R>O+2*ns)).mean()
    return dict(ridge=float(rk),I_ring=float(Ir),I_in=float(Ii),r_in=float(rr[j]),I_out=float(Io),depth=float(1-Ii/Ir) if Ir>0 else np.nan,edge=float(1-Io/Ir) if Ir>0 else np.nan,closed=float(cl),sn=float(Ir/ns))

def both(vis):
    r={}
    for m in ('min','cur'):
        MODE[0]=m; F,g,ns=fit(vis); r[m]=dict(s=F[0][0],p=[float(v) for v in F[0][1]],m=measure(g,ns,F[0][1]),alt=[(x[0],[float(v) for v in x[1]]) for x in F[1:]])
    MODE[0]='min'; return r
