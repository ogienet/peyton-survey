"""joint fit of one lensing event: brightness in every band + Gaia epoch positions -> lens mass"""
import numpy as np,pickle,os,sys
from scipy.optimize import least_squares
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import gast
J0=2455197.5; KAP=8.144
def yr(t): return 2010+(t-J0)/365.25
def bands(r,x):
    t=J0+np.asarray(r['g_obs_time'],'f8'); B={}
    for k in ('g','bp','rp'):
        f=np.asarray(r[k+'_flux'],'f8'); e=np.asarray(r[k+'_flux_error'],'f8'); o=np.isfinite(t)&np.isfinite(f)&np.isfinite(e)&(f>0)&(e>0)
        if o.sum()<8: continue
        m=np.median(f[o]); q=e/m
        if k!='g': o&=q<6*np.median(q[o])
        B['G'+k]=(t[o],f[o]/m,np.hypot(e[o]/m,.004 if k=='g' else .01))
    z=(x or {}).get('ztf')
    if isinstance(z,list):
        for fi,n in ((1,'zg'),(2,'zr'),(3,'zi')):
            c=[p[2] for p in z if p[0]==fi and len(p[2])>=15]
            for j,a in enumerate(sorted(c,key=len,reverse=True)[:2]):
                m=np.median(a[:,1]); f=10**(-.4*(a[:,1]-m)); B[n+(str(j) if j else '')]=(a[:,0]+2400000.5,f,np.hypot(f*a[:,2]/1.0857,.01*f))
    n=(x or {}).get('neo')
    if isinstance(n,list) and len(n)>8:
        a=np.array([[p[0],p[1],p[2],p[5]] for p in n],'f8'); a=a[np.isfinite(a[:,1])&np.isfinite(a[:,2])&(a[:,3]>0)]
        if len(a)>8: m=np.median(a[:,1]); f=10**(-.4*(a[:,1]-m)); B['W1']=(a[:,0]+2400000.5,f,np.hypot(f*a[:,2]/1.0857,.015*f))
    return B
def Au(u): u=np.clip(u,1e-4,1e3); return (u*u+2)/(u*np.sqrt(u*u+4))
def sun_ne(t,ra,de):
    n=t-2451545.0; L=np.radians((280.46+.9856474*n)%360); g=np.radians((357.528+.9856003*n)%360); lam=L+np.radians(1.915*np.sin(g)+.02*np.sin(2*g)); R=1.00014-.01671*np.cos(g)-.00014*np.cos(2*g); ep=np.radians(23.439); X=np.array([R*np.cos(lam),R*np.sin(lam)*np.cos(ep),R*np.sin(lam)*np.sin(ep)]); a,d=np.radians(ra),np.radians(de)
    N=np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]); E=np.array([-np.sin(a),np.cos(a),0]); return N@X,E@X
class Event:
    def __init__(s,B,T,ra,de,t0p,noise=None):
        s.B=B;s.ra,s.de,s.t0p=ra,de,t0p;s.T=T
        for k in B: pass
        s.sun={k:s._dsn(v[0]) for k,v in B.items()}
        # rescale photometric errors so quiet-time scatter is honest
        s.sc={k:1. for k in B}
        if T is not None: s.A5=gast.design(T); s.tT=J0+T[:,0]; s.sT=s._dsn(s.tT); s.noise=noise or 0.; s.eT=np.hypot(T[:,2],s.noise)
    def _dsn(s,t):
        a=np.array(sun_ne(t,s.ra,s.de)); a0=np.array(sun_ne(np.array([s.t0p]),s.ra,s.de)); h=.5; v=(np.array(sun_ne(np.array([s.t0p+h]),s.ra,s.de))-np.array(sun_ne(np.array([s.t0p-h]),s.ra,s.de)))/(2*h); return a-a0-v*(t-s.t0p)
    def vec(s,t,S,p):
        """lens minus source, in Einstein radii, components (parallel, perp') and direction phi"""
        t0,u0,tE,pn,pe=p[:5]; phi=np.arctan2(pe,pn); tau=(t-t0)/tE+pn*S[0]+pe*S[1]; b=u0-pn*S[1]+pe*S[0]; return tau,b,phi
    def phot(s,p,dark=False,full=False):
        R=[];P={}
        for k,(t,f,e) in s.B.items():
            tau,b,_=s.vec(t,s.sun[k],p); A=Au(np.hypot(tau,b)); e=e*s.sc[k]; w=1/e**2
            if dark: c0=(w*A*f).sum()/(w*A*A).sum(); c1=0.
            else:
                W=w.sum(); a=(w*A).sum()/W; m=(w*f).sum()/W; v=(w*(A-a)**2).sum(); c0=(w*(A-a)*(f-m)).sum()/v if v>0 else 0.; c1=m-c0*a
                if c1<0: c0=(w*A*f).sum()/(w*A*A).sum(); c1=0.
                if c0<0: c0,c1=0.,m
            r=(f-c0*A-c1)/e; R.append(r); P[k]=(c0,c1,r)
        return (np.concatenate(R),P) if full else np.concatenate(R)
    def shift(s,p,fs=1.):
        """light-centre shift of the source per unit theta_E: (east,north)"""
        tau,b,phi=s.vec(s.tT,s.sT,p); u2=tau**2+b**2; q=1/(u2+2)
        if fs<.999: A=Au(np.sqrt(u2)); q=q*fs*A/(fs*A+1-fs)
        dE=-(tau*np.sin(phi)-b*np.cos(phi))*q; dN=-(tau*np.cos(phi)+b*np.sin(phi))*q; return dE,dN
    def astro(s,p,th=None,fs=1.,full=False):
        dE,dN=s.shift(p,fs); L=dE*np.sin(s.T[:,3])+dN*np.cos(s.T[:,3]); w=s.T[:,1]
        if th is None: X=np.column_stack([s.A5,L])/s.eT[:,None]; b,*_=np.linalg.lstsq(X,w/s.eT,rcond=None); r=w/s.eT-X@b
        else: X=s.A5/s.eT[:,None]; b,*_=np.linalg.lstsq(X,(w-th*L)/s.eT,rcond=None); r=(w-th*L)/s.eT-X@b; b=np.r_[b,th]
        return (r,b,X) if full else r
