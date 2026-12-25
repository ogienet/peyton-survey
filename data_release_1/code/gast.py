"""Gaia DR4 epoch astrometry: fetch one star's position measurements and fit motion, parallax and a lensing wobble"""
import csv,io,os,sys,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import get
CD=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','gaia','ea'); os.makedirs(CD,exist_ok=True)
def fetch(i):
    f=f'{CD}/{i}.csv'
    if not os.path.exists(f) or os.path.getsize(f)<3000:
        b=get(f'https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD',timeout=240,tries=3)
        if not b.startswith(b'solution_id'): raise RuntimeError(b[:200])
        open(f,'wb').write(b)
    return f
def arr(s):
    return np.array([np.nan if x.strip() in('','NaN','null') else (1. if x.strip()=='true' else 0. if x.strip()=='false' else float(x)) for x in s.strip('()').split(',')])
def load(i):
    R=list(csv.DictReader(open(fetch(i)))); o=[]
    for k,r in enumerate(R):
        t=arr(r['obs_time_tcb']); w=arr(r['centroid_pos_al']); e=arr(r['centroid_pos_error_al']); p=arr(r['scan_pos_angle']); u=arr(r['used_by_agis_al']); 
        for j in range(len(w)):
            if np.isfinite(w[j]) and np.isfinite(e[j]): o.append((t[j]/1e9/86400,w[j],e[j],p[j] if len(p)>1 else p[0],float(r['parallax_factor_al']),u[j],k,float(r['g_mag'] or 'nan')))
    a=np.array(o); return dict(t=a[:,0],w=a[:,1],e=a[:,2],psi=np.radians(a[:,3]),pf=a[:,4],used=a[:,5]>0,tr=a[:,6].astype(int),g=a[:,7],ra0=float(R[0]['ra0']),dec0=float(R[0]['dec0']))
def transits(d,used=True,floor=.05):
    """one along-scan value per transit"""
    o=[]
    for k in np.unique(d['tr']):
        m=(d['tr']==k)&(d['used'] if used else True)
        if m.sum()<3: continue
        w,e=d['w'][m],d['e'][m]; c=np.median(w); g=np.abs(w-c)<5*e; W=1/e[g]**2; x=(W*w[g]).sum()/W.sum(); s=np.sqrt(1/W.sum()); c2=((w[g]-x)**2*W).sum()/max(g.sum()-1,1); o.append((d['t'][m].mean(),x,np.hypot(s*max(1,np.sqrt(c2)),floor),d['psi'][m].mean(),d['pf'][m].mean(),d['g'][m].mean()))
    return np.array(o)
def design(T,t_ref=2740.125): # J2017.5 = 2010.0 + 7.5 yr (days since 2010.0)
    y=(T[:,0]-t_ref)/365.25; s,c=np.sin(T[:,3]),np.cos(T[:,3]); return np.column_stack([s,c,y*s,y*c,T[:,4]])
def wls(A,w,e,noise=None,clip=5):
    k=np.ones(len(w),bool)
    for _ in range(6):
        j=noise or 0.; 
        E=np.hypot(e,j); 
        if noise is None:
            lo,hi=0.,5.
            for __ in range(40):
                j=(lo+hi)/2; E=np.hypot(e,j); X=A[k]/E[k,None]; b,*_=np.linalg.lstsq(X,w[k]/E[k],rcond=None); r=(w-A@b)/E; c=(r[k]**2).sum()/max(k.sum()-A.shape[1],1)
                if c>1: lo=j
                else: hi=j
        X=A[k]/E[k,None]; b,*_=np.linalg.lstsq(X,w[k]/E[k],rcond=None); r=(w-A@b)/E; k2=np.abs(r)<clip
        if (k2==k).all(): break
        k=k2
    C=np.linalg.inv(X.T@X); return b,np.sqrt(np.diag(C)),C,float((r[k]**2).sum()),k,j,r
def lensdesign(T,t0,tE,u0,sg=1,f=1.):
    """columns for a=thetaE*sin(phi), b=thetaE*cos(phi); t0 in days since 2010.0"""
    tau=(T[:,0]-t0)/tE; u2=tau**2+u0**2; q=1/(u2+2); s,c=np.sin(T[:,3]),np.cos(T[:,3]); u=sg*u0
    return np.column_stack([q*(tau*s-u*c),q*(tau*c+u*s)])
