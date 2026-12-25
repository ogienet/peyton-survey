"""Paths in GLEAM (Murchison Widefield Array), four bands. Its beam is several arcminutes wide, so the sources of the LoTSS list are taken out first.
Copies are moved but not turned, by the same steps in every band. All bands together: how much of the light that LOFAR's value predicts (spectral index -0.75) is there, each band weighted by its scatter."""
import sys, os, json, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, hips, gridpic; from scipy import ndimage as nd; from scipy.spatial import cKDTree
beams={'072-103':5.6,'103-134':4.1,'139-170':3.1,'170-231':2.5}; nu={'072-103':88,'103-134':118,'139-170':154,'170-231':200}; px=45.
def smf(a,fw): return nd.gaussian_filter(a,fw*60/px/2.355)
def stat(r,ok,d,ins): c=ok&ins&(d<.08); s=ok&ins&(d>.3)&(d<.6); return (r[c].mean()-r[s].mean(),c.sum()) if c.sum()>20 and s.sum()>60 else (np.nan,0)
def rob(c): q=np.percentile(c,[15.87,50,84.13]); return q[1],(q[2]-q[0])/2
def run(n,path,er,ed,ra0,de0,size,i144,sx,sy,away,want=300):
    N=int(size*3600/px); X,Y,A,D=gridpic.radec(ra0,de0,N,px); h=N*px/3600/2; w=size/2/np.cos(np.radians(de0))+3
    src=pd.read_parquet('.cache/known/dr3_src.parquet',columns=['ra','dec','ftot'],filters=[('ra','>',ra0-w),('ra','<',ra0+w),('dec','>',de0-size/2-2),('dec','<',de0+size/2+2)]); xs,ys=gridpic.xy(ra0,de0,src.ra.values,src.dec.values); i=np.floor((h-xs)/(px/3600)).astype(int); j=np.floor((ys+h)/(px/3600)).astype(int); k=(i>=0)&(i<N)&(j>=0)&(j<N); S=np.zeros((N,N)); np.add.at(S,(j[k],i[k]),src.ftot.values[k])
    ex,ey=gridpic.xy(ra0,de0,er,ed); T=cKDTree(np.stack([ex,ey],1)); d,ix=T.query(np.stack([X.ravel(),Y.ravel()],1),distance_upper_bound=4.); d=d.reshape(N,N); ix=ix.reshape(N,N); ins=(ix>1)&(ix<len(ex)-2); G={}
    for b in beams:
        g=hips.sample(f'IRAP/ov-gso_P_GLEAM_{b}',3,A,D).astype(float)*1000; fw=beams[b]; area=1.133*(fw*60)**2/px**2; M=smf(S,fw)*area*(nu[b]/144)**-.75; ok=np.isfinite(g)&(M<150)&(D<29.7); B=np.stack([M[ok],np.ones(ok.sum())],1)
        for _ in range(4): co=np.linalg.lstsq(B,g[ok],rcond=None)[0]; r=g-co[0]*M-co[1]; s1=1.48*np.median(np.abs(r[ok])); ok&=np.abs(r)<4*s1; B=np.stack([M[ok],np.ones(ok.sum())],1)
        G[b]=(r-nd.gaussian_filter(np.where(ok,r,0),60)/np.maximum(nd.gaussian_filter(ok.astype(float),60),.05),ok)
    real=[stat(*G[b],d,ins) for b in beams]; C=[]; rng=np.random.default_rng(3); tr=0
    while len(C)<want and tr<want*12:
        tr+=1; x,y=rng.uniform(-sx,sx),rng.uniform(-sy,sy)
        if abs(x)<away and (n=='Peyton-R1' or abs(y)<away): continue
        a,b_=int(round(x*3600/px)),int(round(y*3600/px)); d2=np.roll(np.roll(d,a,1),b_,0); i2=np.roll(np.roll(ins,a,1),b_,0); q=[stat(*G[b],d2,i2) for b in beams]
        if all(u[1]>.7*v[1] for u,v in zip(q,real)): C.append([u[0] for u in q])
    C=np.array(C); v=np.array([u[0] for u in real]); O=[]; e=[]; ms=[]
    for t,b in enumerate(beams):
        m,s=rob(C[:,t]); fw=beams[b]; sc=i144*(fw*60/20)**2; lo,hi=sorted((sc*(nu[b]/144)**-.5,sc*(nu[b]/144)**-1.)); e.append(sc*(nu[b]/144)**-.75); ms.append((m,s))
        O.append(dict(number=n,path=path,band_MHz='%d-%d'%tuple(int(z) for z in b.split('-')),beam_arcmin=fw,excess_mJy_per_beam=round(float(v[t]),2),middle_of_copies=round(float(m),2),scatter_of_copies=round(float(s),2),sigma=round(float((v[t]-m)/s),1),copies=len(C),copies_as_high=int((C[:,t]>=v[t]).sum()),expected_from_LOFAR_low=round(float(lo),2),expected_from_LOFAR_high=round(float(hi),2)))
    e=np.array(e); s=np.array([q[1] for q in ms]); W=e/s**2/(e**2/s**2).sum(); av=float(v@W); ac=C@W; m,sg=rob(ac); O.append(dict(number=n,path=path,band_MHz='all four, share of the light that LOFAR predicts',excess_mJy_per_beam=round(av,2),middle_of_copies=round(float(m),2),scatter_of_copies=round(float(sg),2),sigma=round(float((av-m)/sg),1),copies=len(C),copies_as_high=int((ac>=av).sum())))
    for o in O: print({k:o[k] for k in o if k not in('path',)},flush=True)
    return O
if __name__=='__main__':
    P=pd.read_csv('peyton3/tables/thread_paths.csv'); R=[]; q=lambda n:P[(P.number==n)&(P.path=='drawn on the oxygen light')]
    for n,ra0,de0,size,i,sx,sy,aw in (('Peyton-R1',115.7,22.,17.,.0482,5.5,3.,.7),('Peyton-R5',318.7,19.4,15.,.0528,5.,4.5,.8),('Peyton-R6',108.9,25.5,13.,.0583,5.,3.,.7)): a=q(n); R+=run(n,'drawn on the oxygen light',a.ra_deg.values,a.dec_deg.values,ra0,de0,size,i,sx,sy,aw)
    pd.DataFrame(R).to_csv('.cache/fix/gleam_test.csv',index=False)
