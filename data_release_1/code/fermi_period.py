"""blind period search on Gaia DR4 light curves of stars inside unexplained gamma-ray error ellipses"""
import sys,os,time,pickle,ctypes,numpy as np,pandas as pd; F=os.path.dirname(os.path.abspath(__file__)); L=ctypes.CDLL(F+'/../lib/gls.so')
dp=np.ctypeslib.ndpointer('f8',flags='C'); fp=np.ctypeslib.ndpointer('f4',flags='C'); L.gls.argtypes=[dp,dp,dp,ctypes.c_int,ctypes.c_double,ctypes.c_double,ctypes.c_long,fp]
def gls(t,y,e,f0=.6,f1=26.,os_=6.):
    df=1/(os_*(t.max()-t.min())); n=int((f1-f0)/df); o=np.empty(n+512,'f4'); L.gls(t,y,e,len(t),f0,df,n,o); return f0+df*np.arange(n),o[:n]
def prep(r):
    t=np.asarray(r['g_obs_time'],'f8'); f=np.asarray(r['g_flux'],'f8'); e=np.asarray(r['g_flux_error'],'f8'); k=np.isfinite(t)&np.isfinite(f)&np.isfinite(e)&(f>0)&(e>0); t,f,e=t[k],f[k],e[k]
    if len(t)<15: return None
    m=np.median(f); y=f/m; e=e/m; s=1.4826*np.median(np.abs(y-1)); k=(y<1+12*max(s,.02))&(e<6*np.median(e)); o=np.argsort(t[k]); return t[k][o],y[k][o],e[k][o]
def multi(t,y,e,f,nh):
    X=np.column_stack([np.ones_like(t)]+[g(2*np.pi*k*f*t) for k in range(1,nh+1) for g in (np.sin,np.cos)]); w=1/e; c,*_=np.linalg.lstsq(X*w[:,None],y*w,rcond=None); r=(y-X@c)/e; return c,float(r@r)
def search(r):
    q=prep(r)
    if q is None: return None
    t,y,e=q; n=len(t); ee=np.hypot(e,.01+.0*e); s2=max(np.var(y)-np.mean(e**2),0); 
    fr,p=gls(t,y,ee); p[np.abs(fr/4.005-np.round(fr/4.005))*4.005<.3]=0; i=int(np.argmax(p)); pk=float(p[i]); f=fr[i]
    # refine
    ff=np.linspace(f-2/(t[-1]-t[0])/6,f+2/(t[-1]-t[0])/6,81); v=[multi(t,y,ee,x,1)[1] for x in ff]; f=ff[int(np.argmin(v))]; c0=np.sum(((y-np.average(y,weights=ee**-2))/ee)**2)
    c1=min(v); b={}
    for nm,g in (('f',f),('h',f/2)):
        for nh in (2,): b[nm]=multi(t,y,ee,g,nh)[1]
    M=len(fr); lf=((n-3)/2)*np.log10(max(1-pk,1e-9))+np.log10(M/6)
    # second-best independent peak
    k=np.abs(fr-f)>5/(t[-1]-t[0]); p2=float(p[k].max()); a=np.hypot(*multi(t,y,ee,f,1)[0][1:3])
    return dict(n=n,P=1/f,pow=pk,pow2=p2,lfap=lf,amp=float(a),chi0=c0/(n-1),chi1=c1/(n-4),chi2f=b['f']/max(n-6,1),chi2h=b['h']/max(n-6,1),ymin=float(y.min()),ymax=float(y.max()),med_e=float(np.median(e)))
if __name__=='__main__':
    src,out=sys.argv[1:3]; LC=pickle.load(open(src,'rb')); t=time.time(); R=[]; done=set()
    if os.path.exists(out): d=pd.read_csv(out); R=d.to_dict('records'); done=set(d.source_id)
    for k,(i,r) in enumerate(LC.items()):
        if i in done: continue
        try: q=search(r)
        except Exception as x: q=None; print(i,repr(x)[:100])
        if q: R.append(dict(source_id=i,**q))
        if len(R)%500==0: print(len(R),round(time.time()-t),'s',flush=True)
    pd.DataFrame(R).to_csv(out,index=False); print('DONE',len(R),round(time.time()-t),'s')
