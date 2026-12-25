# Run it from the survey folder. PEYTON_WORK is the folder with the working data, PEYTON_SURVEY the one with the lists.
import os
import os, numpy as np, bh, lc, astm
from scipy.optimize import least_squares
KAPPA=8.144
B=os.environ.get('PEYTON_WORK','working_data')+'/second_check/'
class Joint:
    """fast joint light-curve + position chi2. parameters: t0, lnTe, u0, piE(signed), phi[deg], thetaE, g (lens light / unlensed source light in Gaia G, BP, RP, ZTF, WISE; ASAS-SN free)"""
    def __init__(s,data,mode='used',jit=0.0,lum_where='lens'):
        s.data=data; t=astm.load(mode); s.X,s.s,s.c,s.tb=astm.design(t); s.y=t.w.values; s.ef=np.hypot(t.ef.values,jit)
        W=1/s.ef; Xw=s.X*W[:,None]; Q,_=np.linalg.qr(Xw); s.Q=Q; s.W=W; s.yw=s.y*W; s.yw=s.yw-Q@(Q.T@s.yw)
        s.P={k:lc.dP(v[0],lc.T0P,lc.SC(k)) for k,v in data.items()}; s.Pa=lc.dP(s.tb,lc.T0P,1.01)
        s.ndat=sum(len(v[0]) for v in data.values()); s.nast=len(s.y)
    def u(s,t,P,p):
        t0,l,u0,pi,phi=p[:5]; r=np.radians(phi); eE,eN=np.sin(r),np.cos(r); tau=(t-t0)/np.exp(l)
        return -(tau*eE+u0*eN)-pi*P[0], -(tau*eN-u0*eE)-pi*P[1]
    def chi_light(s,p,parts=False):
        g=p[6] if len(p)>6 else 0.0; tot=0; d={}
        for k,(t,v,e) in s.data.items():
            uE,uN=s.u(t,s.P[k],p); a=lc.A(uE*uE+uN*uN); w=1/e**2
            if k.startswith('SN'):
                S=w.sum(); Sa=(w*a).sum(); Saa=(w*a*a).sum(); Sv=(w*v).sum(); Sav=(w*a*v).sum(); D=S*Saa-Sa*Sa
                f=(S*Sav-Sa*Sv)/D; b=(Saa*Sv-Sa*Sav)/D; c=(w*(v-f*a-b)**2).sum()
            else:
                m=(a+g)/(1+g); f=(w*m*v).sum()/(w*m*m).sum(); c=(w*(v-f*m)**2).sum()
            tot+=c; d[k]=c
        return (tot,d) if parts else tot
    def shape(s,p):
        g=p[6] if len(p)>6 else 0.0
        uE,uN=s.u(s.tb,s.Pa,p); u2=uE*uE+uN*uN; u=np.sqrt(u2)
        if g==0: f=1/(u2+2)
        else:
            a=lc.A(u2); f=a*(u2+3)/(u2+2)/(a+g)-1+g/(1+g)
        return (uE*s.s+uN*s.c)*f
    def chi_ast(s,p):
        r=s.yw-s._proj(p[5]*s.shape(p)*s.W); return (r*r).sum()
    def _proj(s,x): return x-s.Q@(s.Q.T@x)
    def best_theta(s,p):
        q=s._proj(s.shape(p)*s.W); return (q@s.yw)/(q@q),1/np.sqrt(q@q)
    def chi(s,p): return s.chi_light(p)+s.chi_ast(p)
def ens(lnp,p0,nstep,seed=0,a=2.0):
    """affine-invariant ensemble sampler (Goodman & Weare)"""
    rng=np.random.default_rng(seed); X=p0.copy(); nw,nd=X.shape; L=np.array([lnp(x) for x in X]); C=np.empty((nstep,nw,nd)); LL=np.empty((nstep,nw)); acc=0
    h=nw//2
    for i in range(nstep):
        for S,O in ((np.arange(h),np.arange(h,nw)),(np.arange(h,nw),np.arange(h))):
            z=((a-1)*rng.random(len(S))+1)**2/a; Y=X[rng.choice(O,len(S))]; N=Y+z[:,None]*(X[S]-Y)
            for j,sj in enumerate(S):
                l=lnp(N[j])
                if np.log(rng.random())<(nd-1)*np.log(z[j])+l-L[sj]: X[sj]=N[j]; L[sj]=l; acc+=1
        C[i]=X; LL[i]=L
    return C,LL,acc/(nstep*nw)
