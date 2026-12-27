"""Light of each source over the same area in four radio surveys. Errors come from copies of the outline laid on the sky around it. Compact neighbors are cut out in all surveys with circles widened by the survey's own sharpness, so every pair of numbers covers the same area."""
import sys; sys.path[:0]=["peyton6"]; import racsbeam
import os,sys,json,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, oddmeas, hips, racs, gridpic; from scipy import ndimage as nd; from concurrent.futures import ProcessPoolExecutor
SV={'RACS':(racs,'RACS/low/I',8,887.5,None,4.),'NVSS':(hips,'NVSS/intensity',5,1400.,45.,12.),'WENSS':(hips,'WENSS',5,325.,54.,14.)}
def one(t):
    res=dict(n=t['n'],label=t['label'])
    try: o,v,big,x,y,sg=oddmeas.measure(t['ra'],t['dec'],t['R'],[tuple(e) for e in t['ex']],None,[tuple(s) for s in t['seeds']],full=True)
    except Exception as e: res['error']=repr(e)[:200]; return res
    res.update(S144=o['S144'],las=o['las'],area=o['area']); pl=abs(np.median(np.diff(y[:,y.shape[1]//2])))*60; bl=1.1331*400.
    for nm,(mod,sv,order,nu,bm,px) in SV.items():
        if nm=='RACS' and t['dec']>41: continue
        if nm=='WENSS' and t['dec']<28.8: continue
        W=max(2*t['R']+4,34.); n=int(W*60/px)//2*2+1
        # exact places instead of the flat approximation
        _,_,A,D=gridpic.radec(t['ra'],t['dec'],n,px); X,Y=[np.asarray(q)*60 for q in gridpic.xy(t['ra'],t['dec'],A,D)]
        try: f=mod.sample(sv,order,A,D).astype(float)*1e3
        except Exception as e: res[nm]=dict(error=repr(e)[:120]); continue
        if np.isfinite(f).mean()<.6: res[nm]=dict(error='no data'); continue
        if nm=='RACS': ba,nb=(racsbeam.best(t['ra'],t['dec'])['area'] or np.nan),0; fw=np.sqrt(ba/1.1331) if ba==ba else np.nan
        else: ba,nb,fw=1.1331*bm*(bm/np.sin(np.radians(t['dec'])) if nm=='WENSS' else bm),0,bm
        if not ba==ba: res[nm]=dict(error='no beam'); continue
        keep=np.ones(big.shape,bool)
        for e in t['ex']: ex,ey=oddmeas.off(t['ra'],t['dec'],e[0],e[1]); keep&=np.hypot(x-ex,y-ey)>np.hypot(e[2],.55*fw/60)
        R=big&keep; S1=float(np.nansum(v[R])*pl*pl/bl)
        # the same area on this survey's grid
        pass
        P=np.stack([x[R],y[R]],1); sx=np.sign(X[0,-1]-X[0,0]); I=np.round((P[:,0]*sx*60/px)+n//2).astype(int); J=np.round(P[:,1]*60/px+n//2).astype(int); m=np.zeros(f.shape); ok=(I>=0)&(I<n)&(J>=0)&(J<n); np.add.at(m,(J[ok],I[ok]),1.); m=(nd.gaussian_filter(m,.6)>.5*np.median(m[m>0])*.6)
        far=np.hypot(X,Y)>t['R']+.5; bg=np.nanmedian(f[far]); q=np.nan_to_num(f-bg); s=1.48*np.nanmedian(np.abs(q[far])); cut=np.clip(q,-6*s,6*s); K=px*px/ba
        S2=float(q[m].sum()*K*(R.sum()*pl*pl)/(m.sum()*px*px)); jj,ii=np.nonzero(m); rng=np.random.default_rng(5); T=[]; c=n//2
        for _ in range(4000):
            dx,dy=rng.integers(-c,c,2); a=rng.integers(0,4); u,w=ii-c,jj-c; u,w=[(u,w),(-w,u),(-u,-w),(w,-u)][a]; i2,j2=u+c+dx,w+c+dy; g_=(i2>=0)&(i2<n)&(j2>=0)&(j2<n)
            if g_.mean()<.97 or m[j2[g_],i2[g_]].mean()>.05: continue
            T.append(cut[j2[g_],i2[g_]].sum()*K/g_.mean())
            if len(T)>=300: break
        T=np.array(T); err=1.48*np.median(np.abs(T-np.median(T))) if len(T)>30 else np.nan; med=np.median(T) if len(T)>30 else 0.
        S2-=med; lim=not S2>3*err; top=max(S2,0)+2*err if lim else S2; al=np.log(top/S1)/np.log(nu/144.) if top>0 else np.nan
        res[nm]=dict(S=round(S2,1),e=round(float(err),1),S144_same_area=round(S1,1),alpha=round(float(al),2),limit=bool(lim),beam=round(float(fw),1),nbeam=nb,copies=len(T),noise=round(float(s),2))
    return res
if __name__=='__main__':
    T=json.load(open(sys.argv[1] if len(sys.argv)>1 else '.cache/r4/list.json')); out=sys.argv[2] if len(sys.argv)>2 else '.cache/r4/spec.json'; M=[]
    with ProcessPoolExecutor(5) as ex:
        for r in ex.map(one,T): M.append(r); print(r['n'],r['label'][:26],r.get('S144'),'|',' | '.join(f"{k} {r[k].get('S')}+-{r[k].get('e')} (of {r[k].get('S144_same_area')}) a{r[k].get('alpha')}{'*' if r[k].get('limit') else ''} b{r[k].get('beam')}" if 'S' in r[k] else f"{k} {r[k].get('error')}" for k in SV if k in r),flush=True)
    json.dump(M,open(out,'w'))
