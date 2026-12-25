"""joint light+position lensing fits for a list of stars. usage: joint.py out.pkl id:t0:tE:u0 ..."""
import sys,os,time,pickle,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); G=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,G+'/../lib')
import gast,ulens,asassn; from ulens import *; from scipy.optimize import least_squares
LC=pickle.load(open(G+'/lc1.pkl','rb')); X=pickle.load(open(G+'/ext1.pkl','rb')); X.update(pickle.load(open(G+'/ext2.pkl','rb'))); EV=pd.read_csv(G+'/events1.csv').set_index('source_id')
def fl(x):
    try: return float(x)
    except Exception: return np.nan
def binb(B,step={'zg':15,'zr':15,'zi':15,'W1':15,'zg1':15,'zr1':15,'zi1':15}):
    O={}
    for k,(t,f,e) in B.items():
        if k not in step: O[k]=(t,f,e); continue
        b=np.floor(t/step[k]).astype(int); T=[]
        for q in np.unique(b):
            m=b==q
            if m.sum()<2: continue
            x=f[m]; md=np.median(x); s=1.4826*np.median(np.abs(x-md)); T.append((t[m].mean(),md,max(1.253*s/np.sqrt(m.sum()),1.253*np.median(e[m])/np.sqrt(m.sum()),.004)))
        if len(T)>=5: O[k]=tuple(np.array(T).T)
    return O
def asband(ra,de):
    best=None
    try: U_=asassn.find(ra,de)
    except Exception: return None
    for u_ in U_[:3]:
        try: s_=asassn.lc(u_)
        except Exception: s_=None
        if not s_: continue
        L=[l for l in s_.split('\n') if l]; h=L[0].split(','); D=[dict(zip(h,l.split(','))) for l in L[1:]]; a=np.array([(fl(d.get('hjd')),fl(d.get('mag','nan').replace('>','')),fl(d.get('mag_err','nan'))) for d in D])
        if len(a)==0: continue
        a=a[np.isfinite(a[:,1])&(a[:,2]<.3)&(a[:,2]>0)]
        if best is None or len(a)>len(best): best=a
    if best is None or len(best)<25: return None
    a=best[np.argsort(best[:,0])]; m=np.median(a[:,1]); f=10**(-.4*(a[:,1]-m)); k=np.abs(a[:,1]-m)<2.2; return a[k,0],f[k],np.hypot(f*a[:,2]/1.0857,.02*f)[k]
def make(i,t0yr):
    T=gast.transits(gast.load(i)); ra,de=float(EV.loc[i].ra),float(EV.loc[i].dec); B=binb(ulens.bands(LC[i],X.get(i))); a=asband(ra,de)
    if a is not None:
        b=binb({'zg':a},{'zg':10}); 
        if 'zg' in b: B['AV']=b['zg']
    # drop position outliers against the quiet model only if far beyond any lensing shift
    A=gast.design(T); b,s,C,c,k,j,r=gast.wls(A,T[:,1],T[:,2]); T=T[np.abs(T[:,1]-A@b)<np.maximum(6*np.hypot(T[:,2],j),4)]
    return Event(B,T,ra,de,J0+(t0yr-2010)*365.25)
def lnl(E,x,dark):
    p=[x[0],x[1],np.exp(x[2]),x[3],x[4]]; r=E.phot(p,dark); a=E.astro(p,th=x[5]); return -.5*(np.minimum(r**2,25).sum()+np.minimum(a**2,25).sum())
def joint(E,p0,th0,dark):
    f=lambda x:np.r_[E.phot([x[0],x[1],np.exp(x[2]),x[3],x[4]],dark),E.astro([x[0],x[1],np.exp(x[2]),x[3],x[4]],th=x[5])]
    return least_squares(f,[p0[0],p0[1],np.log(p0[2]),p0[3],p0[4],th0],x_scale=[3,.1,.1,.1,.1,.3],loss='soft_l1',f_scale=3,max_nfev=250,bounds=([p0[0]-200,-2.5,1.,-3,-3,0],[p0[0]+200,2.5,7.,3,3,40]))
def up(x): return [x[0],x[1],np.exp(x[2]),x[3],x[4]]
def study(i,t0yr,tE,u0,dark):
    E=make(i,t0yr); t0=J0+(t0yr-2010)*365.25; out={}
    for sg in (1,-1):
        S=[]
        for a in (-.3,.05,.3):
            for b in (-.3,.05,.3):
                for u in sorted({round(max(u0,.05),2),.3,.9}):
                    for te in sorted({tE,60}):
                        try: S.append(joint(E,[t0,sg*u,te,a,b],1.,dark))
                        except Exception: pass
        q=min(S,key=lambda z:z.cost); out[sg]=q
    sg=min(out,key=lambda s:out[s].cost); q=out[sg]
    for _ in range(3):
        r,P=E.phot(up(q.x),dark,True)
        for k in P: E.sc[k]*=max(1.,np.sqrt(np.mean(np.clip(P[k][2],-4,4)**2)))
        q=joint(E,up(q.x),q.x[5],dark)
    R={}
    for sg in out:
        q=joint(E,up(out[sg].x),out[sg].x[5],dark); x=q.x; a=E.astro(up(x),th=x[5]); a0=E.astro(up(x),th=0.); r,P=E.phot(up(x),dark,True); R[sg]=dict(L=lnl(E,x,dark),x=x,c0=float((a0**2).sum()),c1=float((a**2).sum()),n=len(a),P={k:(P[k][0],P[k][1],float((P[k][2]**2).mean()),len(P[k][2])) for k in P})
    return E,R
def mcmc(E,x0,dark,nw=32,ns=900,seed=1,spread=(.6,.02,.03,.02,.02,.08)):
    rng=np.random.default_rng(seed); nd=6; ok=lambda y:-2.5<y[1]<2.5 and 1<y[2]<7.5 and abs(y[3])<3 and abs(y[4])<3 and 0<y[5]<40; W=np.array(x0)+rng.normal(size=(nw,nd))*np.array(spread); W[:,5]=np.abs(W[:,5]); L=np.array([lnl(E,w,dark) for w in W]); ch=[];lc=[]
    for s in range(ns):
        for h in (0,1):
            A=np.arange(h,nw,2); Bc=np.arange(1-h,nw,2); z=((rng.random(len(A))+1)**2)/2; J=rng.choice(Bc,len(A)); Y=W[J]+z[:,None]*(W[A]-W[J])
            for a,zz,y in zip(A,z,Y):
                if not ok(y): continue
                l=lnl(E,y,dark)
                if np.log(rng.random())<(nd-1)*np.log(zz)+l-L[a]: W[a]=y;L[a]=l
        ch.append(W.copy());lc.append(L.copy())
    return np.array(ch)[ns//3:].reshape(-1,nd),np.array(lc)[ns//3:].ravel()
if __name__=='__main__':
    out=sys.argv[1]; O=pickle.load(open(out,'rb')) if os.path.exists(out) else {}
    for a in sys.argv[2:]:
        i,t0,tE,u0=a.split(':'); i=int(i); t0,tE,u0=float(t0),float(tE),abs(float(u0)); t=time.time()
        if not os.path.exists(f'{G}/ea/{i}.csv'): print(i,'no astrometry'); continue
        for dark in (True,False):
            if (i,dark) in O: continue
            try:
                E,R=study(i,t0,tE,u0,dark); sg=max(R,key=lambda s:R[s]['L']); C,l=mcmc(E,R[sg]['x'],dark); pie=np.hypot(C[:,3],C[:,4]); M=C[:,5]/(KAP*pie); q=lambda v:np.round(np.percentile(v,[2.5,16,50,84,97.5]),3).tolist(); r=R[sg]
                O[(i,dark)]=dict(R=R,sg=sg,C=C[::7].astype('f4'),q=dict(t0=q(yr(C[:,0])),u0=q(C[:,1]),tE=q(np.exp(C[:,2])),piN=q(C[:,3]),piE=q(C[:,4]),pie=q(pie),th=q(C[:,5]),M=q(M),pirel=q(C[:,5]*pie)),B=E.B,T=E.T,sc=E.sc,t0p=E.t0p)
                print(i,'dark' if dark else 'blend','lnL',{s:round(R[s]['L'],1) for s in R},'t0',round(yr(r['x'][0]),2),'u0',round(r['x'][1],2),'tE',round(np.exp(r['x'][2])),'piE',np.round(r['x'][3:5],3),'| astro',round(r['c0'],1),'->',round(r['c1'],1),'n',r['n'],'| thE',O[(i,dark)]['q']['th'],'M',O[(i,dark)]['q']['M'],'piE',O[(i,dark)]['q']['pie'],'| fG',round(r['P']['Gg'][0]/(r['P']['Gg'][0]+r['P']['Gg'][1]),2),{k:round(v[2],1) for k,v in r['P'].items()},round(time.time()-t),'s',flush=True)
            except Exception as e: print(i,dark,repr(e)[:200],flush=True)
            pickle.dump(O,open(out,'wb'))
