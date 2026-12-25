"""Where do the copies lie that are as bright as a find? Repeats the 1,800 copies of each main path on the LOFAR map (seeds 1 and 11 to 15), lists the brightest piece of every copy that is as high, and counts again without the spots that make them bright."""
import sys, os, json, warnings; warnings.filterwarnings('ignore'); os.environ['OMP_NUM_THREADS']='1'; sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, multiprocessing as mp, measure, othertest as ot, ridge
snr=pd.read_parquet('.cache/known/snr_kernel.parquet'); hii=pd.read_parquet('.cache/known/hii_kernel.parquet'); X=[(62.5,54.2,1.3),(26.5,65.0,.9),(350.87,58.81,2.5),(299.87,40.73,3.),(83.63,22.01,2.),(187.7,12.39,2.),(31.4,64.83,.8),(54.13,45.0,1.)]
K={'Peyton-R3':dict(wc=.07,ws=(.18,.45)),'Peyton-R7':dict(wc=.045,ws=(.11,.24))}; REACH={'Peyton-R1':6.,'Peyton-R2':6.}
WITHOUT={'Peyton-R4':[(75.25,46.67,1.9)],'Peyton-R6':[(110.38,27.71,.35),(113.42,23.07,.35)]}          # right ascension, declination, radius in degrees
def copies(a):
    """the same copies as othertest.chance, with the path of each"""
    ra,dec,reach,seed,ex,k=a; E=ot.excl(snr,hii,X+list(ex)); rng=np.random.default_rng(seed); out=[]; tr=0
    while len(out)<300 and tr<4500:
        tr+=1; p,q=rng.uniform(-reach,reach,2)
        if np.hypot(p,q)<.8: continue
        w=measure.move(ra,dec,p,q,rng.uniform(-180.,180.))
        if ot.hit(*w,E)>.04: continue
        v,c=measure.strip(measure.V,measure.W,*w,**k)
        if np.isfinite(v) and c>.8: out.append((v*1e3,w[0],w[1]))
    return out
def brightest(ra,de,k):
    """middle and value of the brightest seventh or so of a path"""
    n=len(ra); h=max(3,n//14); w=[]
    for j in range(0,n,max(1,n//14)):
        s=slice(max(0,j-h),min(n,j+h+1)); z=measure.strip(measure.V,measure.W,ra[s],de[s],**k)[0]
        if np.isfinite(z): w.append((z*1e3,round(float(ra[j]),2),round(float(de[j]),2)))
    return max(w) if w else (np.nan,np.nan,np.nan)
if __name__=='__main__':
    P=pd.read_csv('peyton3/tables/thread_paths.csv'); R=[]; T=[]
    with mp.get_context('fork').Pool(8) as pool:
        for (n,path),g in P.groupby(['number','path']):
            if 'circle' in path or 'southern' in path: continue
            ra,de=g.ra_deg.values,g.dec_deg.values; k=K.get(n,{}); v=measure.strip(measure.V,measure.W,ra,de,**k)[0]*1e3
            for ex in ([],WITHOUT.get(n)):
                if ex is None: continue
                C=sum(pool.map(copies,[(ra,de,REACH.get(n,4.5),s,ex,k) for s in (1,11,12,13,14,15)]),[]); x=np.array([c[0] for c in C]); hi=sorted((c for c in C if c[0]>=v),key=lambda c:-c[0]); T.append(dict(number=n,path=path,left_out='; '.join(f'{a} {b:+} within {r} degrees' for a,b,r in ex),value_microJy_per_beam=round(float(v),1),copies=len(x),as_high=len(hi),highest_copy=round(float(x.max()),1),height_in_ordinary_scatter=round(float((v-x.mean())/x.std()),1))); print(T[-1],flush=True)
                if not ex:
                    for c in hi: b=brightest(c[1],c[2],k); R.append(dict(number=n,path=path,copy_microJy_per_beam=round(float(c[0]),1),brightest_piece_microJy_per_beam=round(b[0]),ra_deg=b[1],dec_deg=b[2])); print('   ',R[-1],flush=True)
    pd.DataFrame(T).to_csv('.cache/fix/copies_without_spots.csv',index=False); pd.DataFrame(R).to_csv('.cache/fix/high_copies.csv',index=False)
