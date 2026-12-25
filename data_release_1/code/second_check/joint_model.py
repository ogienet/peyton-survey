import numpy as np, bh, lc, astm
from scipy.optimize import least_squares
KAPPA=8.144
t=astm.load('used'); X,s,c,tb=astm.design(t); y=t.w.values; ef=t.ef.values
def uv(tt,t0,tE,u0,piE,phi,scale):
    """signed piE along phi (deg, N through E): lens motion relative to the source, geocentric at T0P"""
    eE,eN=np.sin(np.radians(phi)),np.cos(np.radians(phi)); tau=(tt-t0)/tE
    dE,dN=lc.dP(tt,lc.T0P,scale)
    return -(tau*eE+u0*eN)-piE*dE, -(tau*eN-u0*eE)-piE*dN
def ares(p,full=False,jit=0.0,Xb=None,yb=None,sel=slice(None)):
    t0,ltE,u0,piE,phi=p[:5]
    uE,uN=uv(tb,t0,np.exp(ltE),u0,piE,phi,1.01); u2=uE**2+uN**2; col=(uE*s+uN*c)/(u2+2)
    XX=np.column_stack([X,col])[sel]; co,C,r,chi=astm.gls(XX,y[sel],np.hypot(ef[sel],jit))
    return (co,C,r,chi) if full else r/np.hypot(ef[sel],jit)
def pres(p,data,blend=('SN_bd','SN_bh'),full=False):
    t0,ltE,u0,piE,phi=p[:5]; out={}
    for k,(tt,v,e) in data.items():
        uE,uN=uv(tt,t0,np.exp(ltE),u0,piE,phi,lc.SC(k)); r,co=lc.linfit(lc.A(uE**2+uN**2),v,e,(k in blend)); out[k]=(r,co)
    return out if full else np.concatenate([x[0] for x in out.values()])
def jres(p,data,blend=('SN_bd','SN_bh'),jit=0.0): return np.concatenate([pres(p,data,blend),ares(p,jit=jit)])
XS=np.array([2,.03,.01,.05,3.])
def jfit(data,starts=None,blend=('SN_bd','SN_bh'),jit=0.0,fixpi=None):
    best=None
    for sg in (1,-1):
        for pi0 in ((-.2,.05,.3,.6) if fixpi is None else (fixpi,)):
            for ph in ((15,) if sg>0 else (340,)):
                p0=[2458014,np.log(75),sg*.984,pi0,ph]
                if fixpi is None: f=lambda q:jres(q,data,blend,jit); x0=p0; xs=XS
                else: f=lambda q:jres([q[0],q[1],q[2],fixpi,q[3]],data,blend,jit); x0=[p0[0],p0[1],p0[2],p0[4]]; xs=XS[[0,1,2,4]]
                try: r=least_squares(f,x0,x_scale=xs,max_nfev=200)
                except Exception: continue
                if best is None or r.cost<best.cost-1e-6: best=r
    return best
def full(x,fixpi): return x if fixpi is None else np.array([x[0],x[1],x[2],fixpi,x[3]])
