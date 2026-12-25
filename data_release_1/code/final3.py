# Run it from the survey folder. PEYTON_WORK is the folder with the working data, PEYTON_SURVEY the one with the lists.
import os
"""Peyton Survey, light-curve fits of the lensing candidates, second edition: the older ASAS-SN points are replaced by ASAS-SN Sky Patrol V3 (nightly medians, free share of neighbor light)"""
import os, numpy as np, pandas as pd, sys
from scipy.optimize import least_squares
PS=os.environ.get('PEYTON_WORK','working_data'); SV=os.environ.get('PEYTON_SURVEY','.')
sys.path.insert(0,PS+'/lib'); import ulens; from ulens import Au,sun_ne,J0
yr=lambda jd:(np.asarray(jd,float)-2451544.5)/365.25+2000
b=pd.read_csv(SV+'/data/star_brightness.csv',low_memory=False); cat=pd.read_csv(SV+'/peyton_catalog.csv'); A3=PS+'/asassn3'
def as3(n):
    p=f'{A3}/{n}.csv'
    if not os.path.exists(p): return None
    d=pd.read_csv(p,comment='#'); d=d[(d.quality==0)&(d.flux_err>0)&np.isfinite(d.flux)].copy(); d['cam']=d.band+'_'+d.camera; return d
def v3(n,t0,tE,k=3.5):
    """nightly medians per band; every camera divided by its median over the quiet dates"""
    d=as3(n)
    if d is None or len(d)<60: return {}
    qz=lambda t:abs(t-t0)>k*tE; R=[]
    for c_,x in d.groupby('cam'):
        q=x[qz(x.bjd)]
        if len(q)<25: continue
        m=q.flux.median(); f=x.flux/m; e=x.flux_err/m; g=np.floor(x.bjd-0.5).astype(int)
        for i in f.groupby(g).groups.values():
            v=f.loc[i].values; w=e.loc[i].values
            if len(v)<2: continue
            md=np.median(v); s=max(1.4826*np.median(abs(v-md)),np.median(w)); R.append((c_[0],int(np.floor(x.bjd.loc[i].mean()-.5)),x.bjd.loc[i].mean(),md,1.253*s/np.sqrt(len(v))))
    N=pd.DataFrame(R,columns=['band','night','jd','f','e']); B={}
    for bd,x in N.groupby('band'):
        T=[]
        for _,y in x.groupby('night'):
            w=1/np.maximum(y.e,.02)**2; T.append((y.jd.mean(),np.median(y.f) if len(y)>2 else (w*y.f).sum()/w.sum(),w.sum()**-.5))
        T=np.array(T)
        if len(T)>=15: B[f'ASASSN3|{bd}|']=(T[:,0],T[:,1],np.hypot(T[:,2],.015))
    return B
def bands_of(num,t0,tE):
    q=b[(b.number==num)&(b.survey!='ASAS-SN')]; B={}
    for (sv,bd,cam),g in q.assign(camera=q.camera.fillna('')).groupby(['survey','band','camera']):
        t=g.julian_date.values.astype(float); v=g.value.values.astype(float); e=g.error.values.astype(float); u_=g.unit.iloc[0]
        k=np.isfinite(t)&np.isfinite(v)&np.isfinite(e)&(e>0); t,v,e=t[k],v[k],e[k]
        if len(t)<8: continue
        if 'mag' in u_.lower(): m=np.median(v); f=10**(-.4*(v-m)); er=f*e/1.0857
        else: m=np.median(v); f=v/m; er=e/m
        if sv.startswith('Gaia') and bd in('BP','RP'): k=er<6*np.median(er); t,f,er=t[k],f[k],er[k]
        fl={'Gaia':.004 if bd=='G' else .01}.get('Gaia' if sv.startswith('Gaia') else '',.01 if 'ZTF' in sv else .015); er=np.hypot(er,fl*f); B[f'{sv.split()[0]}|{bd}|{cam}']=(t,f,er)
    B.update(v3(num,t0,tE)); return B
def dsn(t,t0p,ra,de):
    a=np.array(sun_ne(t,ra,de)); a0=np.array(sun_ne(np.array([t0p]),ra,de)); h=.5; v=(np.array(sun_ne(np.array([t0p+h]),ra,de))-np.array(sun_ne(np.array([t0p-h]),ra,de)))/(2*h); d=a-a0-v*(t-t0p); return d[0],d[1]
def lin(A,f,e,mode):
    w=1/e**2
    if mode=='dark': return (w*A*f).sum()/(w*A*A).sum(),0.
    S=w.sum(); a=(w*A).sum()/S; m=(w*f).sum()/S; v=(w*(A-a)**2).sum(); s=(w*(A-a)*(f-m)).sum()/v if v>1e-12*S else 0.; c=m-s*a
    if mode=='blend':
        if c<0: return (w*A*f).sum()/(w*A*A).sum(),0.
        if s<0: return 0.,m
    return s,c
def umodel(x,t,ra,de,t0p):
    tau=(t-x[0])/np.exp(x[1]); u0=x[2]
    if len(x)>3 and (x[3] or x[4]):
        dn,d_=dsn(t,t0p,ra,de); return np.sqrt((tau+x[3]*dn+x[4]*d_)**2+(u0-x[3]*d_+x[4]*dn)**2)
    return np.sqrt(tau**2+u0**2)
def resid(x,B,sc,ra,de,t0p,mode,full=False,shape='lens'):
    R=[];P={}
    for k,(t,f,e) in B.items():
        ee=e*sc[k]; A=Au(np.maximum(umodel(x,t,ra,de,t0p),1e-5)) if shape=='lens' else np.exp(-.5*((t-x[0])/np.exp(x[1]))**2)
        s,c=lin(A,f,ee,'free' if k.startswith('ASASSN3') and mode=='dark' else mode); r=(f-s*A-c)/ee; R.append(r)
        if full: P[k]=(s,c,r,A)
    return (np.concatenate(R),P) if full else np.concatenate(R)
def fit(B,sc,ra,de,starts,mode,par=False,shape='lens',t0p=None):
    best=None
    for s in starts:
        x0=list(s[:3])+(list(s[3:5]) if par else []); lo=[x0[0]-250,1.0,-2.5]+([-3,-3] if par else []); hi=[x0[0]+250,6.6,2.5]+([3,3] if par else [])
        if shape!='lens': x0=x0[:2]; lo=lo[:2]; hi=hi[:2]
        x0=np.clip(x0,np.array(lo)+1e-4,np.array(hi)-1e-4)
        try: q=least_squares(resid,x0,args=(B,sc,ra,de,t0p,mode,False,shape),loss='soft_l1',f_scale=3,x_scale=([5,.2,.2]+([.1,.1] if par else []))[:len(x0)],bounds=(lo,hi),max_nfev=120)
        except Exception: continue
        if best is None or q.cost<best.cost: best=q
    return best
c2=lambda r: float(np.minimum(r**2,25).sum())
def study(num,l,thr=30):
    c=cat[cat.number==num].iloc[0]; ra,de=float(c.ra_deg),float(c.dec_deg); t0,tE,u0=l['t0'],l['tE'],max(abs(l['u0']),.02); B=bands_of(num,t0,tE); sc={k:1. for k in B}; t0p=l.get('t0p',t0)
    ST=[(t0,np.log(tE),u0),(t0,np.log(tE*.6),min(u0*1.4+.1,1.8)),(t0,np.log(min(tE*1.6,600)),max(u0*.6,.02)),(t0,np.log(30),.5),(t0,np.log(90),.3)]
    q=fit(B,sc,ra,de,ST,'blend')
    for _ in range(2):
        r,P=resid(q.x,B,sc,ra,de,t0p,'blend',True)
        for k in B:
            uu=umodel(q.x,B[k][0],ra,de,t0p); m=uu>2.
            if m.sum()<6: m=np.ones(len(uu),bool)
            sc[k]=max(1.,sc[k]*np.sqrt(np.mean(np.clip(P[k][2][m],-4,4)**2)))
        q=fit(B,sc,ra,de,[q.x]+ST[:3],'blend')
    o=dict(number=num,sc=sc,t0p=t0p,c_blend=c2(resid(q.x,B,sc,ra,de,t0p,'blend')))
    qd=fit(B,sc,ra,de,[q.x]+ST,'dark'); o['c_dark']=c2(resid(qd.x,B,sc,ra,de,t0p,'dark'))
    qg=fit(B,sc,ra,de,[(t0,np.log(max(tE*.5,3)),0),(t0,np.log(tE),0),(t0,np.log(15),0),(t0,np.log(60),0)],'free',shape='gauss'); o['c_gauss']=c2(resid(qg.x,B,sc,ra,de,t0p,'free',shape='gauss'))
    S=[tuple(qd.x[:3])+(a,b_) for a in (-.25,.05,.25) for b_ in (-.25,.05,.25)]+[tuple(np.r_[qd.x[0],qd.x[1],-qd.x[2]])+(a,b_) for a in (-.25,.25) for b_ in (-.25,.25)]
    if l.get('par'): S=[(t0,np.log(tE),sg*u0,l['piN'],l['piE']) for sg in (1,-1)]+S
    qp=fit(B,sc,ra,de,S,'dark',par=True,t0p=t0p); o['c_par']=c2(resid(qp.x,B,sc,ra,de,t0p,'dark'))
    par=o['c_dark']-o['c_par']>thr; x=qp.x if par else qd.x; Jm=(qp if par else qd).jac; r,P=resid(x,B,sc,ra,de,t0p,'dark',True)
    try: se=np.sqrt(np.diag(np.linalg.inv(Jm.T@Jm)))
    except Exception: se=np.full(len(x),np.nan)
    tt=np.linspace(x[0]-800,x[0]+800,32001); A=Au(np.maximum(umodel(x,tt,ra,de,t0p),1e-5)); ip=int(np.argmax(A)); amp={}
    for k,(t,f,e) in B.items():
        Am=Au(np.maximum(umodel(x,t,ra,de,t0p),1e-5))-1
        if (Am>.25*(min(A[ip],50)-1)).sum()<1: continue
        w=1/(e*sc[k])**2; X=np.column_stack([np.ones(len(t)),Am]); Cc=np.linalg.inv((X*w[:,None]).T@X); bb=Cc@((X*w[:,None]).T@f); amp[k]=(bb[1]/bb[0],np.sqrt(Cc[1,1])/bb[0],int((Am>.25*(min(A[ip],50)-1)).sum()),float(np.max(f)))
    o.update(par=par,t0=x[0],e_t0=se[0],tE=np.exp(x[1]),e_tE=np.exp(x[1])*se[1],u0=abs(x[2]),su0=x[2],e_u0=se[2],piN=x[3] if par else np.nan,piE=x[4] if par else np.nan,e_pi=(se[3],se[4]) if par else None,tpk=tt[ip],Amax=A[ip],amp=amp,chi=c2(r),n=len(r),P={k:(v[0],v[1],float(np.mean(np.clip(v[2],-5,5)**2)),len(v[2])) for k,v in P.items()})
    return o,B
