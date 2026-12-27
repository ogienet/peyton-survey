"""Are the wide sources of wide2.py in other surveys too? The fit of widetest.py with the outline and the light of wide2.py, and with RACS (smoothed to 45 arcseconds) as one more survey.
Every field also has copies of the source laid on other places and turned by quarter turns: their scatter is the error."""
import os,sys,json,time,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
sys.path.insert(1,'peyton6')
import numpy as np, widetest, widelobes, wide2, gridpic, racs, sv, racsbeam; from scipy import ndimage as nd
widetest.SV['RACS']=('RACS',887.5,15.,2.0,[(.75,.75)]); GET=sv.get; CUR={}
def racsmap(ra,de,size,N):
    px=5.; n=int(size*3600/px)//2*2+1; p=f'.cache/r5/racscal_{ra:.3f}_{de:.3f}_{size}_{N}.npy'
    if os.path.exists(p): return np.load(p)
    _,_,A,D=gridpic.radec(ra,de,n,px); f=racs.sample('RACS/low/I',8,A,D)
    if f is None or np.isfinite(f).mean()<.6: return None
    f=f.astype(float)*1e3; ba=racsbeam.best(ra,de)['area']
    if not ba: return None
    b=np.sqrt(ba/1.1331); ok=np.isfinite(f); q=np.nan_to_num(f-np.nanmedian(f)); s=np.sqrt(max(45.**2-b*b,1.))/2.3548/px; g=nd.gaussian_filter(q,s)/np.maximum(nd.gaussian_filter(ok.astype(float),s),.3)*45.**2/b**2
    # the survey grid of the fit: N pixels of 15 arcseconds, east left, north up
    c=(np.arange(N)-(N-1)/2)*size*3600/N/px+n//2; yy,xx=np.meshgrid(c,c,indexing='ij'); X,_=gridpic.xy(ra,de,A[n//2,[0,-1]],D[n//2,[0,-1]]); g=g if X[0]>X[1] else g[:,::-1]
    o=nd.map_coordinates(g,[yy,xx],order=1); o=np.where(o==0,1e-9,o).astype('f4'); np.save(p,o); return o
def get(lab,ra,de,size,N): return racsmap(ra,de,size,N) if lab=='RACS' else GET(lab,ra,de,size,N)
def measure(ra,dec,size,seeds,z=None,join=None):
    t=CUR['t']; m,(l,S,sg,fp,mask,X,Y)=wide2.wide(t['ra'],t['dec'],t['R'],[tuple(q) for q in t.get('own',())],seeds=[tuple(q) for q in t.get('seeds',())],ex=t.get('ex')); px=5.; n=l.shape[0]; _,_,A,D=gridpic.radec(ra,dec,n,px)
    return dict(flux_144_mJy=m['S144'],size_arcmin=m['las']),dict(px=px,R=fp,A=A,D=D,F=np.where(mask,S,l),b=l,g=~mask)
widelobes.measure=measure; sv.get=get; widetest.sv.get=get; widetest.widelobes.measure=measure
def one(j):
    t,name=j; CUR['t']=t; o=dict(no=t['n'],ra=t['ra'],dec=t['dec'],size=2*(t['R']+7),seeds=[],home=(0,0,0,None),join=None)
    try: z=widetest.run(o,name); return None if z is None else z[0]
    except Exception: import traceback; return dict(no=t['n'],survey=name,error=traceback.format_exc()[-500:])
def surveys(d): return (['GLEAM'] if d<28 else [])+(['WENSS'] if d>29.5 else [])+(['RACS'] if d<40 else [])+['NVSS']
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    T=json.load(open(sys.argv[1])); out=sys.argv[2]; J=[(t,s) for t in T for s in surveys(t['dec'])]; R=[]
    with ProcessPoolExecutor(3) as ex:
        for z in ex.map(one,J):
            if z: z={k:(float(v) if isinstance(v,(np.floating,np.integer)) else v) for k,v in z.items()}; R.append(z); print(z.get('no'),z.get('survey'),z.get('error') or (z['flux_mJy'],z['err'],z['sigma'],z['index'],z['index_err'],z['as_high'],z['copies'],z['share_used'],z['compact_ratio']),flush=True)
    json.dump(R,open(out,'w'))
