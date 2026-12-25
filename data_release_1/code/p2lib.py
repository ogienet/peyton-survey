# Run it from the survey folder. PEYTON_WORK is the folder with the working data, PEYTON_SURVEY the one with the lists.
import os
import numpy as np, pandas as pd, pathlib, pickle
from astropy.time import Time
PS=pathlib.Path(os.environ.get('PEYTON_WORK','working_data')); day=lambda t:[Time(x,format='jd').strftime('%Y-%m-%d') for x in np.atleast_1d(t)]
OFF=0.50000
def asas3():
    """nightly light of Peyton-2 in ASAS-3, grades A to C, divided by the median of the 25 neighbors on the same image"""
    T,C=pickle.load(open(PS/'known/asas3_cmp.pkl','rb')); g=lambda a:a[(a[:,-1]<=3)&(a[:,1]<25)]; T=g(T); base=np.median(T[:,1]); off={}
    for c in C:
        a=g(c[2]); m=np.median(a[:,1])
        for t,x in zip(a[:,0],a[:,1]): off.setdefault(round(t,4),[]).append(x-m)
    r=[]
    for t in T:
        o=off.get(round(t[0],4),[]); z=np.median(o) if len(o)>=6 else np.nan; s=1.4826*np.median(np.abs(np.array(o)-z)) if len(o)>=6 else np.nan
        r.append(((t[0]-2000)*365.25+2451544.5+OFF,t[1]-base-(z if np.isfinite(z) else 0),z,s,len(o),t[-1]))
    d=pd.DataFrame(r,columns=['jd','dm','off','spread','ncmp','grade']).sort_values('jd'); d['f']=10**(-.4*d.dm); d['date']=day(d.jd.values); return d
def asassn():
    d=pd.read_csv(PS/'asassn3/Peyton-2.csv',comment='#'); d=d[(d.quality==0)&(d.flux_err>0)&np.isfinite(d.flux)].copy(); d['cam']=d.band+'_'+d.camera; R=[]
    for c,x in d.groupby('cam'):
        q=x[(x.bjd<2458560)|((x.bjd>2459000)&(x.bjd<2461300))]
        if len(q)<25: continue
        R.append(x.assign(f=x.flux/q.flux.median(),n=np.floor(x.bjd-.5).astype(int))[['bjd','n','f','cam']])
    A=pd.concat(R); N=A.groupby('n').agg(jd=('bjd','mean'),f=('f','median'),lo=('f','min'),hi=('f','max'),k=('f','size'),cams=('cam','nunique')).reset_index(); N=N[~((N.f<.3)|((N.k<2)&(N.f<.9)))]; N['date']=day(N.jd.values); return N
