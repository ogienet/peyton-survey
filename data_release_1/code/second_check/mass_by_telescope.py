"""Which telescope moves the mass of the lens of Peyton-1?

A joint fit of Gaia's positions and of the light of any set of telescopes, with a program of its own (paper I, version 3, Section 4).
Every parallax vector is equally likely. Run it from the folder data_release_1; each case takes one to two minutes:
    python code/second_check/mass_by_telescope.py . all all_noztf all_ztffree
all: all data. all_noztf: without ZTF. all_ztffree: the level of ZTF in 2018 may shift by 0.4%, as in the fit of Exploring the Universe.
More cases stand at the end of the file. On December 25, 2026 it gave 2.20 (1.61 to 3.58), 3.01 (2.01 to 5.28) and 2.71 (1.83 to 4.58) solar masses."""
import numpy as np, pandas as pd, sys, time
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
import astropy.units as un
R=(sys.argv[1] if len(sys.argv)>1 else '.').rstrip('/')+'/'; RA,DE=np.radians(253.64525501),np.radians(-1.22838555); KAP=8.144; T0P=2458010.0
Eh=np.array([-np.sin(RA),np.cos(RA),0]); Nh=np.array([-np.sin(DE)*np.cos(RA),-np.sin(DE)*np.sin(RA),np.cos(DE)])
def sunpos(t,scale=1.):
    T=Time(np.atleast_1d(t),format='jd',scale='tdb'); e=get_body_barycentric_posvel('earth',T)[0]; s=get_body_barycentric_posvel('sun',T)[0]
    return (s-e).xyz.to(un.au).value*scale
def proj(t,scale=1.): X=sunpos(t,scale); return Eh@X,Nh@X          # parallax displacement (E,N) of a source with unit parallax = position of the Sun seen from the observer
def dP(t,scale=1.):
    E,N=proj(t,scale); E0,N0=proj(T0P); Ep,Np=proj(T0P+.5); Em,Nm=proj(T0P-.5)
    return E-E0-(Ep-Em)*(t-T0P), N-N0-(Np-Nm)*(t-T0P)
def arr(s): return np.array([np.nan if x.strip().lower() in ('nan','null','') else float(x) for x in str(s).strip('()[] ').split(',')])
def positions(sys_floor=0.0):
    p=pd.read_csv(R+'tables/peyton1_positions.csv'); out=[]
    for r in p.itertuples():
        al,e,h,T=arr(r.centroid_pos_al),arr(r.centroid_pos_error_al),arr(r.scan_pos_angle),arr(r.obs_time_tcb)
        if not np.isfinite(r.obs_time_bary_corr if r.obs_time_bary_corr==r.obs_time_bary_corr else np.nan): continue
        used=np.array([x.strip()=='true' for x in str(r.used_by_agis_al).strip('()').split(',')])
        k=np.isfinite(al*e*h*T)&(e>0)&used; k[0]=False
        if k.sum()<3: continue
        m=np.median(al[k]); s=max(1.4826*np.median(abs(al[k]-m)),np.median(e[k])); g=k&(abs(al-m)<4*s); w=1/e[g]**2; v=(w*al[g]).sum()/w.sum(); c=max(((al[g]-v)**2*w).sum()/max(g.sum()-1,1),1.)
        out.append((np.mean(T[g])/86400e9+2455197.5+r.obs_time_bary_corr/86400e9,np.radians(np.mean(h[g])),r.parallax_factor_al,v,np.sqrt(c/w.sum()+sys_floor**2),g.sum()))
    d=np.array(sorted(out)); return d
class Fit:
    def __init__(s,bands,astro=True,ast_scale=None,ztf_free18=False,verbose=True):
        s.D={}
        L=pd.read_csv(R+'lightcurves/Peyton-1.csv'); quiet=lambda t:(abs(t-2458014)>420)
        def add(name,t,f,e,blend,floor,qmask=None):
            med=np.median(f[quiet(t)]) if quiet(t).sum()>5 else np.median(f); 
            s.D[name]=[t,f,np.hypot(e,floor),blend,None]
        for b,fl in (('G',.0015),('BP',.004),('RP',.004)):
            if b not in bands: continue
            x=L[(L.survey=='Gaia DR4')&(L.band==b)]; m=np.median(x.value[abs(x.julian_date-2458014)>420]); add(b,x.julian_date.values,(x.value/m).values,(x.error/m).values,False,fl)
        def nightly(x,mag,per):
            f=10**(-.4*(x.value-x.value.median())) if mag else x.value/x.value.median(); e=f*x.error*.921 if mag else x.error/x.value.median()
            y=pd.DataFrame(dict(t=x.julian_date,f=f,e=e)); y['n']=np.floor((y.t-.5)/per); r=[]
            for _,g in y.groupby('n'):
                w=1/g.e**2; md=np.median(g.f); g=g[abs(g.f-md)<5*np.maximum(g.e,.03)]; 
                if len(g)==0: continue
                w=1/g.e**2; r.append((g.t.mean(),(w*g.f).sum()/w.sum(),w.sum()**-.5))
            return np.array(r).T
        if 'ASASSN' in bands:
            x=L[L.survey.str.startswith('ASAS')]
            for c,y in x.groupby('camera'): 
                y=y[y.error>0]
                if len(y)<40: continue
                t,f,e=nightly(y,False,1.); add('SN_'+c,t,f,e,True,.01)
        if 'ZTF' in bands:
            for b in 'gr':
                y=L[(L.survey=='ZTF')&(L.band==b)]; t,f,e=nightly(y,True,1.); add('ZTF_'+b,t,f,e,False,.004)
                if ztf_free18: s.D['ZTF_'+b][4]=(t<2458480)
        if 'WISE' in bands:
            for b in ('W1','W2'):
                y=L[(L.survey=='NEOWISE')&(L.band==b)]; t,f,e=nightly(y,True,100.); add(b,t,f,e,False,.015)
        if 'ATLAS' in bands:
            x=L[L.survey.str.startswith('ATLAS')]
            for (b,c),y in x.groupby(['band','camera']):
                if len(y)<8: continue
                add(f'ATLAS_{b}_{c[-2:]}',y.julian_date.values,(y.value/1800.).values,(y.error/1800.).values,True,.01)
        # stretch errors to the scatter around a first model
        q0=np.array([2458014.1,np.log(75.),.985,0.,.05]); s.P={k:dP(v[0],1.01 if k in ('G','BP','RP') else 1.) for k,v in s.D.items()}
        for it in range(2):
            for k,v in s.D.items():
                r=s.res(q0,k)[:len(v[0])]; sc=max(1.4826*np.median(abs(r-np.median(r))),np.sqrt(np.mean(np.minimum(r**2,9)))) ; v[2]=v[2]*max(sc,.05); keep=abs(s.res(q0,k)[:len(v[0])])<5
                if keep.sum()<len(keep):
                    for j in range(3): v[j]=v[j][keep]
                    if v[4] is not None: v[4]=v[4][keep]
                    s.P[k]=dP(v[0],1.01 if k in ('G','BP','RP') else 1.)
        s.astro=astro
        if astro:
            d=positions(); s.ta=d[:,0]; S,C=np.sin(d[:,1]),np.cos(d[:,1]); yr=(d[:,0]-2457936.5)/365.25; s.S,s.C=S,C
            X=np.column_stack([S,C,d[:,2],yr*S,yr*C]); s.Xa=X; s.ya=d[:,3]; s.ea=d[:,4].copy(); s.Pa=dP(s.ta,1.01); s._setup()
            if ast_scale=='scatter':        # scale to reduced chi2 = 1 for the best lens
                c,th,q=s.ast(q0); n=len(s.ya)-6; s.ea*=np.sqrt(max(c/n,1e-9)); s.scale=np.sqrt(c/n); s._setup()
            elif ast_scale: s.ea*=ast_scale; s._setup()
        if verbose: print({k:(len(v[0]),round(float(np.median(v[2])),4)) for k,v in s.D.items()},'positions',len(s.ya) if astro else 0,'scale',getattr(s,'scale',1))
    def _setup(s):
        W=1/s.ea; s.Wa=W; s.Q,_=np.linalg.qr(s.Xa*W[:,None]); y=s.ya*W; s.yw=y-s.Q@(s.Q.T@y)
    def u(s,t,P,q):
        pE,pN=q[3],q[4]; p=np.hypot(pE,pN)+1e-12; eE,eN=pE/p,pN/p; tau=(t-q[0])/np.exp(q[1])
        return -(tau*eE+q[2]*eN)-p*P[0], -(tau*eN-q[2]*eE)-p*P[1]
    def res(s,q,k):
        t,f,e,bl,fr=s.D[k]; x,y=s.u(t,s.P[k],q); z=x*x+y*y; A=(z+2)/np.sqrt(z*(z+4)); X=[A]
        if bl: X.append(np.ones_like(A))
        if fr is not None: X.append(fr*1.*.0+fr)       # own zero point for the 2018 season
        X=np.array(X).T/e[:,None]; Y=f/e
        if fr is not None:                        # prior of 0.4% on the 2018 offset
            X=np.vstack([X,[0]*(X.shape[1]-1)+[1/.004]]); Y=np.r_[Y,0]
        c=np.linalg.solve(X.T@X,X.T@Y); return Y-X@c
    def ast(s,q):
        x,y=s.u(s.ta,s.Pa,q); z=x*x+y*y; g=(s.S*x+s.C*y)/(z+2)*s.Wa; g=g-s.Q@(s.Q.T@g); gg=g@g; th=(g@s.yw)/gg; return ((s.yw-th*g)**2).sum(),th,gg
    def lnp(s,q):
        if not (2457960<q[0]<2458070 and np.log(20)<q[1]<np.log(400) and abs(q[2])<4 and np.hypot(q[3],q[4])<1.5): return -np.inf
        c=sum((s.res(q,k)**2).sum() for k in s.D)
        if s.astro:
            a,th,gg=s.ast(q)
            if th<=0: return -np.inf
            c+=a+np.log(gg)
        return -.5*c
    def sample(s,nw=40,ns=2500,seed=1,burn=700):
        rng=np.random.default_rng(seed); X=np.array([[2458014+rng.normal()*1.5,np.log(76)+rng.normal()*.05,(.985+rng.normal()*.01)*(1 if i%2 else -1),rng.normal()*.08,rng.normal()*.12+.08] for i in range(nw)]); L=np.array([s.lnp(x) for x in X]); C=[];h=nw//2
        for i in range(ns):
            # two sign groups cannot mix by stretch moves in u0, so each half of walkers keeps its sign; swap step flips u0
            for S,O in ((np.arange(0,nw,2),)*2,(np.arange(1,nw,2),)*2):
                O=S; z=((2-1)*rng.random(len(S))+1)**2/2
                for j,a in enumerate(S):
                    b=rng.choice(O[O!=a]); y=X[b]+z[j]*(X[a]-X[b]); l=s.lnp(y)
                    if np.log(rng.random())<4*np.log(z[j])+l-L[a]: X[a]=y;L[a]=l
            for a in rng.choice(nw,6,replace=False):
                y=X[a].copy(); y[2]=-y[2]; l=s.lnp(y)
                if np.log(rng.random())<l-L[a]: X[a]=y;L[a]=l
            if i>=burn: C.append(np.c_[X.copy(),L])
        C=np.concatenate(C); 
        if s.astro:
            th=[]
            for q in C[::7]: a,t,gg=s.ast(q); th.append(t+rng.normal()/np.sqrt(gg))
            C=C[::7]; th=np.array(th); M=th/(KAP*np.hypot(C[:,3],C[:,4])); return C,th,M
        return C,None,None
def pct(x,p=(2.5,16,50,84,97.5)): return np.percentile(x,p)
if __name__=='__main__':
    which=sys.argv[2:] or ['all','all_noztf','all_ztffree']
    runs={'gaia':dict(bands=['G','BP','RP']),'gaia_sc':dict(bands=['G','BP','RP'],ast_scale='scatter'),
      'gaia_sn':dict(bands=['G','BP','RP','ASASSN']),'gaia_ztf':dict(bands=['G','BP','RP','ZTF']),'gaia_ztffree':dict(bands=['G','BP','RP','ZTF'],ztf_free18=True),
      'gaia_atlas':dict(bands=['G','BP','RP','ATLAS']),'gaia_wise':dict(bands=['G','BP','RP','WISE']),
      'all':dict(bands=['G','BP','RP','ASASSN','ZTF','WISE','ATLAS']),'all_sc':dict(bands=['G','BP','RP','ASASSN','ZTF','WISE','ATLAS'],ast_scale='scatter'),
      'all_noztf':dict(bands=['G','BP','RP','ASASSN','WISE','ATLAS']),'all_noatlas':dict(bands=['G','BP','RP','ASASSN','ZTF','WISE']),'all_ztffree':dict(bands=['G','BP','RP','ASASSN','ZTF','WISE','ATLAS'],ztf_free18=True)}
    for w in which:
        t=time.time(); F=Fit(**runs[w]); C,th,M=F.sample(); b=C[np.argmax(C[:,5])]
        c0=((F.yw)**2).sum(); a,t1,g=F.ast(b[:5])
        print(w,'mass %.2f (%.2f to %.2f; 95%% %.2f to %.1f)'%tuple(pct(M)[[2,1,3,0,4]]),'thetaE %.2f (%.2f to %.2f)'%tuple(pct(th)[[2,1,3]]),'tE %.0f (%.0f to %.0f)'%tuple(np.exp(pct(C[:,1])[[2,1,3]])),'|piE| %.3f (%.3f to %.3f)'%tuple(pct(np.hypot(C[:,3],C[:,4]))[[2,1,3]]),'positions chi2 %.0f -> %.0f'%(c0,a),'%.0f s'%(time.time()-t),flush=True)
