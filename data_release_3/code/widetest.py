"""Are the wide glows in other surveys too? LOFAR's own picture of the glow is smeared to the other telescope's beam and fitted to that telescope's map,
together with the compact sources (LoTSS list; the bright ones each with an amplitude of their own), a constant and a slope. The amplitude is the ratio of the two flux densities.
Scatter: the same fit with the glow moved to other places in the field and turned by quarter turns."""
import sys, os, json, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, widelobes, widelist, gridpic, sv; from scipy import ndimage as nd
SV={'GLEAM':('GLEAM 170-231 MHz',200.,45.,3.2,[(2.4,2.6),(2.4,3.0),(2.6,3.4),(2.6,4.0),(2.8,4.6)]),'WENSS':('WENSS',325.,20.,2.4,None),'NVSS':('NVSS',1400.,15.,2.0,[(.75,.75)])}
def smear(S,fx,fy,px): s=60/px/2.3548; return nd.gaussian_filter(S,(fy*s,fx*s))*1.1331*fx*fy*3600/px**2
def deposit(N,px,x,y,v): h=N*px/3600/2; i=np.floor((h-x)/(px/3600)).astype(int); j=np.floor((y+h)/(px/3600)).astype(int); k=(i>=0)&(i<N)&(j>=0)&(j<N); S=np.zeros((N,N)); np.add.at(S,(j[k],i[k]),v[k]); return S
def run(o,name,ncopy=200,seed=5):
    lab,nu,px,size,beams=SV[name]; ra0,de0=o['ra'],o['dec']
    if beams is None: beams=[(.9,.9/np.sin(np.radians(de0)))]
    N=int(round(size*3600/px)); G=sv.get(lab,ra0,de0,size,N)
    if G is None or not np.isfinite(G).any(): return None
    G=G.astype(float); fin=np.isfinite(G)&(G!=0); m,d=widelobes.measure(o['ra'],o['dec'],o['size'],o['seeds'],z=o['home'][3],join=o['join']); R=d['R']; bp=1.1331*(20/d['px'])**2
    gx,gy=gridpic.xy(ra0,de0,d['A'],d['D']); W=deposit(N,px,gx[R],gy[R],d['F'][R]/bp); base=np.median(d['b'][d['g']&~R])
    # inside LOFAR's cutout every compact source is taken from the map itself; the bright ones get an amplitude of their own
    c=~d['g']; cm=np.where(c,(d['b']-base-d['F'])/bp,0.); cm[:2]=cm[-2:]=0; cm[:,:2]=cm[:,-2:]=0; lb,k=nd.label(nd.binary_dilation(c,iterations=2)); fl=np.bincount(lb.ravel(),cm.ravel(),k+1); big=[]; C=np.zeros((N,N)); lim_=80 if name!='NVSS' else 150
    for q in np.flatnonzero(fl>lim_):
        if q==0: continue
        z=(lb==q)&c; big.append(deposit(N,px,gx[z],gy[z],cm[z]))
    z=c&~np.isin(lb,np.flatnonzero(fl>lim_)[np.flatnonzero(fl>lim_)>0]); C=deposit(N,px,gx[z],gy[z],cm[z])
    w=size/2/np.cos(np.radians(de0))+1; s=pd.read_parquet('.cache/known/dr3_src.parquet',columns=['ra','dec','ftot'],filters=[('ra','>',ra0-w),('ra','<',ra0+w),('dec','>',de0-size/2-.5),('dec','<',de0+size/2+.5)]); xs,ys=gridpic.xy(ra0,de0,s.ra.values,s.dec.values)
    hh=o['size']/120.-.02; inside=(np.abs(xs)<hh)&(np.abs(ys)<hh); f=s.ftot.values.astype(float); br=(~inside)&(f>(150 if name!='NVSS' else 250)); S=deposit(N,px,xs[~inside&~br],ys[~inside&~br],f[~inside&~br])
    yy,xx=np.mgrid[-1:1:N*1j,-1:1:N*1j]; best=None; g3=np.stack([np.ones(N*N),xx.ravel(),yy.ravel()],1)
    def solve(cols,ok): 
        B=np.concatenate([np.stack([c_.ravel() for c_ in cols],1),g3],1); co=np.linalg.lstsq(B[ok.ravel()],G[ok],rcond=None)[0]; return co,(G.ravel()-B@co).reshape(N,N)
    PS=[deposit(N,px,xs[[i]],ys[[i]],f[[i]]) for i in np.flatnonzero(br)]
    for fx,fy in beams:
        cols=[smear(W,fx,fy,px),smear(S,fx,fy,px),smear(C,fx,fy,px)]+[smear(q,fx,fy,px) for q in big]+[smear(q,fx,fy,px) for q in PS]; cols=[c_ for c_ in cols if c_.max()>0]; ok=fin.copy()
        for _ in range(4): co,r=solve(cols,ok); sg=1.48*np.median(np.abs(r[ok]-np.median(r[ok]))); ok=fin&(np.abs(r)<6*sg)
        if best is None or sg<best[0]: best=(sg,fx,fy,cols,ok,co,r)
    sg,fx,fy,cols,ok,co,r=best; unit=co[1]; w0=cols[0]
    # second step: take the compact sources away and leave out every place where they are brighter than three times the scatter
    Mc=sum(co[i]*cols[i] for i in range(1,len(cols))); Gs=G-Mc; ok=ok&(np.abs(Mc)<3*sg); g_=Gs[ok]
    if (G[w0>.3*w0.max()]==0).mean()>.2: return None     # not covered
    def proj(vs): Q,_=np.linalg.qr(np.concatenate([np.stack([v[ok] for v in vs],1),g3[ok.ravel()]],1) if vs else g3[ok.ravel()]); return Q
    Q0=proj([]); v=w0[ok]; v=v-Q0@(Q0.T@v); y=g_-Q0@(Q0.T@g_); a=(v@y)/(v@v); Q=proj([w0]); y=g_-Q@(Q.T@g_); seen=float((w0*ok).sum()/w0.sum())
    rng=np.random.default_rng(seed); A=[]; lim=int((size/2-m['size_arcmin']/60*.55)*3600/px); sep=m['size_arcmin']*60/px; tr=0
    while len(A)<ncopy and tr<ncopy*30:
        tr+=1; dx,dy=rng.integers(-lim,lim+1,2)
        if np.hypot(dx,dy)<sep: continue
        t_=np.rot90(w0,rng.integers(4)); t_=t_[:, ::-1] if rng.random()<.5 else t_; T=nd.shift(t_,(dy,dx),order=1,cval=0.)
        if not .8*seen<(T*ok).sum()/w0.sum()<1.25*seen: continue
        v=T[ok]; v=v-Q@(Q.T@v); A.append((v@y)/(v@v))
    A=np.array(A); q=np.percentile(A,[15.87,50,84.13]); sc=(q[2]-q[0])/2; scale=1000. if unit<.02 else 1.  # Jy or mJy per beam
    al=lambda x: np.log(x)/np.log(nu/144) if x>0 else np.nan
    return dict(no=o['no'],survey=name,MHz=nu,beam=f'{fx:.2f}x{fy:.2f}',ratio=round(a*scale,4),middle=round(q[1]*scale,4),scatter=round(sc*scale,4),sigma=round((a-q[1])/sc,1),copies=len(A),as_high=int((A>=a).sum()),compact_ratio=round(unit*scale,3),flux_mJy=round((a-q[1])*scale*m['flux_144_mJy'],1),err=round(sc*scale*m['flux_144_mJy'],1),index=round(al((a-q[1])*scale),2),index_err=round(sc/max(a-q[1],1e-9)/abs(np.log(nu/144)),2),flux144=m['flux_144_mJy'],share_used=round(seen,2)),dict(G=G,Gs=Gs,r=r,cols=cols,co=co,ok=ok,a=a)
def one(j):
    try: z=run(*j); return None if z is None else z[0]
    except Exception as e: import traceback; return dict(no=j[0]['no'],survey=j[1],error=traceback.format_exc()[-400:])
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    J=[(o,n) for o in widelist.WIDE+widelist.KNOWN for n in ((('GLEAM',) if o['dec']<29 else ('WENSS',))+('NVSS',))]
    with ProcessPoolExecutor(6) as ex: out=list(ex.map(one,J))
    out=[{k:(float(v) if isinstance(v,(np.floating,np.integer)) else v) for k,v in z.items()} for z in out if z]
    json.dump(out,open('.cache/wide/widetest.json','w'))
