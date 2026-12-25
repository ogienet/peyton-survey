# Run it from the survey folder. PEYTON_WORK is the folder with the working data, PEYTON_SURVEY the one with the lists.
import os
import os, sys, json, numpy as np
import bh
from scipy.optimize import least_squares
B=os.environ.get('PEYTON_WORK','working_data')+'/second_check/'
floor=json.load(open(B+'floor.json'))
EXTRA={'G_G':0.0015}     # minimum error floor for G (robust quiet scatter 0.22 per cent against 0.21 quoted)
def get(use_floor=True, bands=None):
    o=bh.load_phot(); r={}
    for k,(t,v,e) in o.items():
        if bands is not None and k not in bands: continue
        s=max(floor[k],EXTRA.get(k,0)) if use_floor else 0
        ee=np.sqrt(e**2+s**2); ok=np.ones(len(t),bool)
        if k=='G_BP': ok&=~((abs(t-2456913.2353)<.01)|(abs(t-2457773.2349)<.01))
        if k=='G_RP': ok&=~((abs(t-2457401.5138)<.01)|(abs(t-2457646.8023)<.01)|(abs(t-2458199.3319)<.01))
        if k=='ZTF_g': ok&=~(abs(t-2459270.94)<.01)
        r[k]=(t[ok],v[ok],ee[ok])
    return r
def linfit(prof,v,e,blend,prior=None):
    """v = Fs*prof + Fb ; returns residual/err and Fs,Fb. if not blend: Fb=0 (prof is A). """
    if blend:
        X=np.vstack([prof,np.ones_like(prof)]).T
    else: X=prof[:,None]
    W=1/e; c,_,_,_=np.linalg.lstsq(X*W[:,None],v*W,rcond=None)
    return (v-X@c)*W, c
_cache={}
def dP(t,t0p,scale):
    key=(len(t),t[0],t[-1],t0p,scale)
    if key in _cache: return _cache[key]
    E,N=bh.parfac(t,bh.RA_A,bh.DE_A,scale); h=0.5
    E0,N0=bh.parfac(np.array([t0p]),bh.RA_A,bh.DE_A,scale)
    Ep,Np=bh.parfac(np.array([t0p+h]),bh.RA_A,bh.DE_A,scale); Em,Nm=bh.parfac(np.array([t0p-h]),bh.RA_A,bh.DE_A,scale)
    # the linear part is always taken with Earth (scale 1) so all observatories share one frame
    E1,N1=bh.parfac(np.array([t0p]),bh.RA_A,bh.DE_A,1.0)
    Ep,Np=bh.parfac(np.array([t0p+h]),bh.RA_A,bh.DE_A,1.0); Em,Nm=bh.parfac(np.array([t0p-h]),bh.RA_A,bh.DE_A,1.0)
    vE,vN=(Ep-Em)/(2*h),(Np-Nm)/(2*h)
    r=(E-E1-vE*(t-t0p), N-N1-vN*(t-t0p)); _cache[key]=r
    return r
T0P=2458010.0
def uvec(t,t0,tE,u0,piEN=0,piEE=0,scale=1.0):
    """source minus lens in theta_E, (E,N). lens moves along direction of piE (geocentric at T0P). u = -[ (t-t0)/tE e + u0 e_perp ] - piE*dP """
    piE=np.hypot(piEN,piEE)
    if piE>0: eE,eN=piEE/piE,piEN/piE
    else: eE,eN=0.0,1.0
    # e_perp = rotate e by +90 deg from N through E:  (eE,eN)->( eN, -eE)
    tau=(t-t0)/tE
    uE=-(tau*eE+u0*eN); uN=-(tau*eN-u0*eE)
    if piE>0:
        dE,dN=dP(t,T0P,scale); uE=uE-piE*dE; uN=uN-piE*dN
    return uE,uN
def A(u2): 
    u=np.sqrt(u2); return (u2+2)/(u*np.sqrt(u2+4))
def SC(k): return 1.01 if k.startswith('G_') else 1.0
def model_prof(k,t,p):
    t0,ltE,u0=p[:3]; pn,pe=(p[3],p[4]) if len(p)>3 else (0,0)
    uE,uN=uvec(t,t0,np.exp(ltE),u0,pn,pe,SC(k)); return A(uE**2+uN**2)
def resid(p,data,blend):
    out=[]
    for k,(t,v,e) in data.items():
        b = blend if isinstance(blend,bool) else (k in blend)
        r,_=linfit(model_prof(k,t,p),v,e,b); out.append(r)
    return np.concatenate(out)
def coefs(p,data,blend):
    out={}
    for k,(t,v,e) in data.items():
        b = blend if isinstance(blend,bool) else (k in blend)
        prof=model_prof(k,t,p); r,c=linfit(prof,v,e,b)
        X=np.vstack([prof,np.ones_like(prof)]).T if b else prof[:,None]
        C=np.linalg.inv((X/e[:,None]).T@(X/e[:,None])); out[k]=(c,C,(r**2).sum(),len(t))
    return out
