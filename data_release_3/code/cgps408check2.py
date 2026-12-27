"""Second measurement at 408 MHz, step 2 of 4, by another instance of the AI that did not know which of the eight paths were real. It builds a model of the compact sources, fits it to the map, and puts artificial shells into the map to see how much of them survives the fit."""
import os; os.chdir(os.environ.get('CS_WORKDIR',os.getcwd()))
exec(open('.cache/check408/ck.py').read())
import time;from scipy import sparse;from scipy.sparse.linalg import lsqr;from scipy.ndimage import median_filter;from scipy.spatial import cKDTree
t0=time.time()
m,w,T=load();n=pd.read_parquet('.cache/check408/n.parquet');s=pd.read_parquet('.cache/check408/s.parquet')
BW=1.075;CAL=1.0
nx=np.c_[n.l*np.cos(np.radians(n.b)),n.b];sx=np.c_[s.l*np.cos(np.radians(s.b)),s.b]
ts=cKDTree(sx);tn=cKDTree(nx)
S144=np.array([s.ftot.values[q].sum() for q in ts.query_ball_point(nx,40/3600)])
ncov=np.array([len(q) for q in ts.query_ball_point(nx,0.2)])/ (np.pi*.04)
cov=ncov>150
al=np.log(np.maximum(n.s.values,.1)/np.maximum(S144,.1))/np.log(1400/144)
good=(S144>0)&(al>-1.6)&(al<1)
S408=np.where(good,S144*(408/144)**al,np.where(cov,n.s*(408/1400)**0.0,n.s*(408/1400)**-0.75))
prs=np.where(good,.12,.35)
print('nvss with lofar',good.mean(),'cov',cov.mean(),'al',np.percentile(al[good],[16,50,84]))
# faint lofar only sources, compact, away from NVSS
d,_=tn.query(sx);f=(d>40/3600)&(s.dcmaj<25)
sf=s[f];Sf=np.minimum(sf.ftot*(408/144)**-.75,sf.ftot*(408/144)**(np.log(2.2/sf.ftot)/np.log(1400/144)))
print('faint lofar',f.sum(),Sf.describe().round(3).to_dict())
def stamps(t,F,R=9):
    e=npa(t.ra.values,t.dec.values);k=kperjy(t.dec.values)/1e3*CAL/BW**2
    sd=np.sin(np.radians(t.dec.values));x0,y0=lb2xy(t.l.values,t.b.values);cb=np.cos(np.radians(t.b.values))
    o=np.arange(-R,R+1);OY,OX=np.meshgrid(o,o,indexing='ij');OY=OY.ravel();OX=OX.ravel()
    ix=np.rint(x0).astype(int)[:,None]+OX;iy=np.rint(y0).astype(int)[:,None]+OY
    dl=-(ix-x0[:,None])*D*cb[:,None]*60;db=(iy-y0[:,None])*D*60
    ns=dl*e[0][:,None]+db*e[1][:,None];ew=dl*e[1][:,None]-db*e[0][:,None]
    v=(k*F)[:,None]*np.exp(-4*np.log(2)*((ew/(2.8*BW))**2+(ns/(2.8*BW/sd[:,None]))**2))
    ok=(ix>=0)&(ix<NX)&(iy>=0)&(iy<NY)&(v>1e-4*k[:,None]*F[:,None])
    r=np.broadcast_to(np.arange(len(t))[:,None],ix.shape)
    return sparse.csc_matrix((v[ok],((iy*NX+ix)[ok],r[ok])),shape=(NX*NY,len(t)))
A=stamps(n,S408)
prior=(A@np.ones(len(n))).reshape(NY,NX)
faint=np.zeros(NX*NY)
for i in range(0,len(sf),40000):
    q=sf.iloc[i:i+40000];faint+=stamps(q,Sf.values[i:i+40000],R=6)@np.ones(len(q))
faint=faint.reshape(NY,NX)
print('prior built',time.time()-t0)
M0=np.where(np.isfinite(m),m,50.)
def fit(M,it=2):
    a=np.ones(A.shape[1]);mod=prior
    for _ in range(it):
        r=np.clip(M-mod,-1e3,1e3);bg=median_filter(r,size=21)
        sig=np.sqrt(2.**2+(.08*prior)**2);sig=np.where(np.isfinite(m)&(w>.05),sig,1e4).ravel()
        W=sparse.diags(1/sig)
        Aw=W@A;AA=sparse.vstack([Aw@sparse.diags(prs)]).tocsr()
        y=(M-bg-prior).ravel()/sig
        z=lsqr(AA,y,damp=1.0,iter_lim=60)[0]
        a=np.maximum(1+prs*z,0);mod=(A@a).reshape(NY,NX)
    return a,mod
a,mod=fit(M0);print('fit',time.time()-t0,'scale pctl',np.percentile(a[good],[5,16,50,84,95]).round(2),np.percentile(a[~good],[5,16,50,84,95]).round(2))
b=good&(S408>50);print('bright good median scale',np.median(a[b]))
np.savez('.cache/check408/maps.npz',m=m,w=w,prior=prior,faint=faint,mod=mod,ngood=good)
hp=lambda r:np.nanstd(np.clip((r-median_filter(np.nan_to_num(r),21))[150:-150,900:3500],-8,8))
print('clipped rms raw,prior,fit',hp(m),hp(m-prior),hp(m-mod),hp(m-mod-faint))
# injection of each path into map -> refit
p=pd.read_csv('.cache/check408/paths.csv')
inj=np.zeros_like(M0)
Y,X=np.mgrid[0:NY,0:NX]
for k,g in p.groupby('path'):
    c=SkyCoord(g.ra_deg.values,g.dec_deg.values,unit='deg').galactic;b0=c.b.deg.mean();cb=np.cos(np.radians(b0))
    # shift the injected copy 0.0 deg: on the true place
    x,y=lb2xy(c.l.deg,c.b.deg);h=g.inner_half_width_deg.iloc[0]
    xs=np.concatenate([np.linspace(x[i],x[i+1],10) for i in range(len(x)-1)]);ys=np.concatenate([np.linspace(y[i],y[i+1],10) for i in range(len(y)-1)])
    x1,x2,y1,y2=int(xs.min())-20,int(xs.max())+20,int(ys.min())-20,int(ys.max())+20
    q=cKDTree(np.c_[xs*cb,ys]*D).query(np.c_[X[y1:y2,x1:x2].ravel()*cb,Y[y1:y2,x1:x2].ravel()]*D)[0].reshape(y2-y1,x2-x1)
    inj[y1:y2,x1:x2]+=3.0*np.exp(-.5*(q/(h*.8))**2)
a2,mod2=fit(M0+inj);np.savez('.cache/check408/inj.npz',inj=inj,mod2=mod2);print('done',time.time()-t0)
