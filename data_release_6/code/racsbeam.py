"""How much light a point source of 1 mJy leaves in the RACS maps at a place, as the effective area of the beam in square arcseconds. The maps of the CDS keep the sharpness of each field, which differs, and do not say it.
Two ways: single sources of the field against the survey's own source list (Hale et al. 2021, declination up to +30), or against LoTSS and NVSS, whose light is carried to the frequency of RACS along a straight spectrum. The second way gives a larger area by SECOND, the middle of the fields that have both, and is divided by it."""
import os,sys,json,urllib.request,urllib.parse; sys.path[:0]=[os.getcwd(),'peyton6']
import numpy as np, pandas as pd, gridpic, racs
from scipy.spatial import cKDTree
SECOND=1.08; MEMO='.cache/racs_areas.json'; _L=None
def _uv(r,d): r,d=np.radians(r),np.radians(d); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],1)
def lists():
    global _L
    if _L is None:
        S=pd.read_parquet('.cache/known/dr3_src.parquet',columns=['ra','dec','ftot','fpk']); S=S[S.ftot>10].reset_index(drop=True); N=pd.read_parquet('.cache/r7/nvss.parquet'); _L=(S,cKDTree(_uv(S.ra.values,S.dec.values)),N,cKDTree(_uv(N.ra.values,N.dec.values)))
    return _L
def hale(ra,dec,r):
    u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':'J/other/PASA/38.58/galcut','-c':f'{ra:.5f} {dec:+.5f}','-c.rm':r,'-out.max':5000,'-out':'RAJ2000,DEJ2000,Ftot,Fpk'}); t=urllib.request.urlopen(u,timeout=80).read().decode('utf8','replace'); L=[l.split('\t') for l in t.splitlines() if l and not l.startswith('#')]
    if len(L)<4: return np.zeros((0,4))
    h=[x.strip() for x in L[0]]; k=[h.index(x) for x in ('RAJ2000','DEJ2000','Ftot','Fpk')]; o=[]
    for v in L[3:]:
        try: o.append([float(v[i]) for i in k])
        except Exception: pass
    return np.array(o).reshape(-1,4)
def _sum(f,q,ok,X,Y,px,x,y):
    r=np.hypot(X-x,Y-y); g=r<.75; k=(r>1.)&(r<1.6); return (q[g].sum()-np.median(q[k])*g.sum())*px*px if ok[g].all() else np.nan
def _mid(v):
    v=np.array([a for a in v if a==a and a>0])
    if len(v)<4: return None
    m=float(np.median(v)); return dict(area=m,n=len(v),err=float(1.48*np.median(np.abs(v-m))/m/np.sqrt(len(v))*1.25))
def area(ra,dec,survey='RACS/low/I',half=40.):
    nu={'RACS/low/I':887.5,'RACS/mid/I':1367.5}[survey]; px=5. if 'low' in survey else 3.; S,Ts,N,Tn=lists(); n=int(2*half*60/px)//2*2+1; _,_,A,D=gridpic.radec(ra,dec,n,px); X,Y=[np.asarray(q)*60 for q in gridpic.xy(ra,dec,A,D)]; f=racs.sample(survey,8,A,D).astype(float)*1e3; ok=np.isfinite(f); q=np.nan_to_num(f-np.nanmedian(f)); at=lambda a,b:[float(np.ravel(v)[0])*60 for v in gridpic.xy(ra,dec,np.array([a]),np.array([b]))]; o={}
    if 'low' in survey and dec<30:
        H=hale(ra,dec,half*1.4)
        if len(H):
            P=np.array([at(*h[:2]) for h in H]); v=[]
            for (x,y),(a,b,F,pk) in zip(P,H):
                if not 6<F<800 or F>1.25*pk or max(abs(x),abs(y))>half-2: continue
                d=np.hypot(P[:,0]-x,P[:,1]-y)
                if ((d>0)&(d<1.8)).any(): continue
                v.append(_sum(f,q,ok,X,Y,px,x,y)/F)
            o['list']=_mid(v)
    I=np.array(Ts.query_ball_point(_uv([ra],[dec])[0],2*np.sin(np.radians(half*1.45/60)/2))); s=S.iloc[I]; v=[]
    for r in s[(s.ftot>40)&(s.ftot<4*s.fpk)].itertuples():
        x,y=at(r.ra,r.dec)
        if max(abs(x),abs(y))>half-2: continue
        near=s[(np.hypot((s.ra-r.ra)*np.cos(np.radians(dec)),s.dec-r.dec)*60<1.8)&(s.index!=r.Index)]
        if len(near) and near.ftot.sum()>.08*r.ftot: continue
        d,j=Tn.query(_uv([r.ra],[r.dec])[0]); F=float(N.s.iloc[j])
        if d>np.radians(12/3600) or F<8 or N['maj'].iloc[j]>40: continue
        al=np.log(F/r.ftot)/np.log(1400/144)
        if -1.4<al<-.2: v.append(_sum(f,q,ok,X,Y,px,x,y)/(r.ftot*(nu/144)**al))
    o['spectra']=_mid(v); return o
def best(ra,dec,survey='RACS/low/I'):
    k=f'{survey} {ra:.2f} {dec:+.2f}'; M=json.load(open(MEMO)) if os.path.exists(MEMO) else {}
    if k not in M:
        o=area(ra,dec,survey); s=o.get('spectra'); l=o.get('list'); c=SECOND if 'low' in survey else 1.; M[k]=dict(area=l['area'],how='list',n=l['n'],err=l['err']) if l else (dict(area=s['area']/c,how='spectra',n=s['n'],err=s['err']) if s else dict(area=None,how='none',n=0,err=None)); M[k]['both']=[l and l['area'],s and s['area']]
        N=json.load(open(MEMO)) if os.path.exists(MEMO) else {}; N.update(M); json.dump(N,open(MEMO+f'.{os.getpid()}','w')); os.replace(MEMO+f'.{os.getpid()}',MEMO)
    return M[k]
