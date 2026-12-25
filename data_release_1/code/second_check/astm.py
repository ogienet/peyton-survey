import numpy as np, bh, lc
from scipy.optimize import least_squares, minimize, minimize_scalar, brentq
TREF=2457900.0
def load(mode='used'):
    t=bh.load_ast(mode); return t
def design(t):
    tb=t.jd.values+np.nan_to_num(t.bary.values); s=np.sin(np.radians(t.psi.values)); c=np.cos(np.radians(t.psi.values)); T=(tb-TREF)/365.25
    return np.vstack([s,T*s,c,T*c,t.pf.values]).T, s, c, tb
def shift(tb,p,flux_ratio=0.0):
    """centroid shift (E,N) in units of theta_E; p=[t0,ln tE,u0,piEN,piEE] ; flux_ratio = lens light / unlensed source light (0 = dark)"""
    uE,uN=lc.uvec(tb,p[0],np.exp(p[1]),p[2],p[3] if len(p)>3 else 0,p[4] if len(p)>3 else 0,1.01)
    u2=uE**2+uN**2; return uE/(u2+2),uN/(u2+2)
def shift_dir(tb,t0,tE,u0,phi):
    """no-parallax shift for a lens moving toward position angle phi (deg, N through E) relative to the source"""
    eE,eN=np.sin(np.radians(phi)),np.cos(np.radians(phi)); tau=(tb-t0)/tE
    uE=-(tau*eE+u0*eN); uN=-(tau*eN-u0*eE); u2=uE**2+uN**2
    return uE/(u2+2),uN/(u2+2)
def gls(X,y,sig):
    W=1/sig; c,_,_,_=np.linalg.lstsq(X*W[:,None],y*W,rcond=None); r=y-X@c; C=np.linalg.inv((X*W[:,None]).T@(X*W[:,None]))
    return c,C,r,((r*W)**2).sum()
def ml_jitter(X,y,ef):
    """maximum (restricted) likelihood extra noise per transit"""
    def nll(ls):
        s=np.exp(ls); sg=np.sqrt(ef**2+s**2); c,C,r,chi=gls(X,y,sg)
        return .5*chi+np.log(sg).sum()-.5*np.linalg.slogdet(C)[1]
    o=minimize_scalar(nll,bounds=(np.log(1e-3),np.log(3)),method='bounded'); s=np.exp(o.x)
    return s,-o.fun
