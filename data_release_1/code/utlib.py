# Run it from the survey folder. PEYTON_WORK is the folder with the working data, PEYTON_SURVEY the one with the lists.
import os
import sys, pickle, pathlib, numpy as np, pandas as pd
PS_=os.environ.get('PEYTON_WORK','working_data'); G=pathlib.Path(PS_)/'gaia'; sys.path.insert(0,str(G)); sys.path.insert(0,PS_+'/lib')
src=open(G/'final3.py').read(); exec(compile(src,'final3','exec'))
F0=pickle.load(open(G/'final3.pkl','rb')); F={}
for k,o in (F0.items() if isinstance(F0,dict) else enumerate(F0)): F[int(str(o.get('number',k)).split('-')[-1])]=o
def loadU():
    U={}
    for k,v in pickle.load(open(G/'untimely_all.pkl','rb')).items(): U[int(str(k).split('-')[-1])]=v
    try: U[4]=pickle.load(open(G/'untimely_4.pkl','rb')) if 4 not in U else U[4]
    except Exception as e: print(e)
    for p in (G/'ut').glob('*.pkl'): U[int(p.stem)]=pickle.load(open(p,'rb'))
    return U
def visits(n,U,rmax=1.6,band=1):
    """one flux per visit: detections flagged primary, nearest to the star, mean of the coadds of the same visit"""
    c=cat[cat.number==f'Peyton-{n}'].iloc[0]; x=U[n]; x=x[(x.band==band)&(x.sep<rmax)]
    if 'primary' in x: x=x[x.primary==1]
    if len(x)==0: return None
    x=x.sort_values('sep').drop_duplicates(['EPOCH','coadd_id']); g=x.groupby(np.round(x.MJDMEAN/20).astype(int))
    r=[(y.MJDMEAN.mean()+2400000.5,np.average(y.flux,weights=1/y.dflux**2),(1/y.dflux**2).sum()**-.5,y.fracflux.mean(),y.rchi2.mean(),y.sep.mean(),len(y)) for _,y in g]
    return pd.DataFrame(r,columns=['jd','f','e','frac','rchi2','sep','k'])
def amodel(n,t):
    o=F[n]; c=cat[cat.number==f'Peyton-{n}'].iloc[0]; x=[o['t0'],np.log(o['tE']),o['su0']]+([o['piN'],o['piE']] if o['par'] else [])
    return Au(np.maximum(umodel(x,np.atleast_1d(np.asarray(t,float)),float(c.ra_deg),float(c.dec_deg),o['t0p']),1e-5))

_nw=b[b.survey.str.startswith('NEOWISE')]
def exposures(n):
    x=_nw[_nw.number==f'Peyton-{n}']; return np.unique(np.round(x.julian_date.astype(float).values,4))
def visits2(n,U,rmax=1.6,band=1):
    """one flux per visit with the lens model averaged over the real exposure times of that visit (single-exposure table), else over its first and last date"""
    x=U[n]; x=x[(x.band==band)&(x.sep<rmax)&(x.primary==1)]
    if len(x)==0: return None
    ex=exposures(n); r=[]
    for _,y in x.sort_values('sep').drop_duplicates(['EPOCH','coadd_id']).groupby(np.round(x.MJDMEAN/20).astype(int)):
        w=1/y.dflux**2; a,z=y.MJDMIN.min()+2400000.5,y.MJDMAX.max()+2400000.5; t=ex[(ex>a-.2)&(ex<z+.2)]; k=len(t)
        if k<4: t=np.linspace(a,z,9)
        A=amodel(n,t); r.append((t.mean(),np.average(y.flux,weights=w),w.sum()**-.5,y.fracflux.mean(),y.sep.mean(),k,A.mean(),A.min(),A.max(),a,z))
    return pd.DataFrame(r,columns=['jd','f','e','frac','sep','nexp','A','Alo','Ahi','first','last'])
def slope2(n,band,U,rmax=1.6,full=False):
    v=visits2(n,U,rmax,band)
    if v is None or len(v)<6: return None
    A=v.A.values; q=A<1.03
    if q.sum()<4: q=A<np.quantile(A,.6)+1e-9
    m=np.median(v.f[q]); f=v.f.values/m; e=np.maximum(v.e.values/m,.015); s=max(1.,np.sqrt(np.mean(np.clip((f[q]-1)/e[q],-4,4)**2))); e=e*s
    X=np.column_stack([np.ones(len(f)),A-1]); w=1/e**2; C=np.linalg.inv((X*w[:,None]).T@X); b_=C@((X*w[:,None]).T@f); k=int(np.argmax(A)); o=F[n]
    r=dict(n=n,band=band,visits=len(v),quiet=int(q.sum()),scale=float(s),slope=b_[1]/b_[0],err=np.sqrt(C[1,1])/b_[0],Amax=A.max(),fpk=f[k],epk=e[k],tpk=v.jd[k]-o['t0'],nexp=int(v.nexp[k]),frac=v.frac.median(),mag=22.5-2.5*np.log10(m),nin=int((A>1.05).sum()))
    return (r,v.assign(fn=f,en=e)) if full else r
