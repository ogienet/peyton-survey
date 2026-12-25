"""Measures a traced shell or thread in LOFAR and in other telescopes' surveys. Chance level: the same shape moved and turned at random nearby, never onto a known remnant, gas cloud or very strong source."""
import numpy as np, pandas as pd, healpy as hp, json, measure, othersky, ridge, known, time
K='.cache/known/'
def bright():
    s=pd.read_parquet(K+'snr.parquet') if __import__('os').path.exists(K+'snr.parquet') else None; return s
def excl(snr,hii,extra=()):
    r=[(a,b,m/120+.12) for a,b,m in zip(snr['_RAJ2000'],snr['_DEJ2000'],snr['MajDiam'])]+[(a,b,c/3600+.08) for a,b,c in zip(hii['_RAJ2000'],hii['_DEJ2000'],hii['Rad']) if c>240]+list(extra)
    r=np.array(r,float); u=np.stack(hp.ang2vec(r[:,0],r[:,1],lonlat=True)); return u,np.cos(np.radians(r[:,2]))
def hit(ra,dec,E): U=ridge.unit(ra,dec); return ((U@E[0].T)>E[1][None]).any(1).mean()
def chance(Va,Wa,ra,dec,E,n=300,reach=6.,away=.8,seed=1,mincov=.8,maxrot=180.,**k):
    rng=np.random.default_rng(seed); out=[]; tr=0
    while len(out)<n and tr<n*15:
        tr+=1; a,b=rng.uniform(-reach,reach,2)
        if np.hypot(a,b)<away: continue
        q=measure.move(ra,dec,a,b,rng.uniform(-maxrot,maxrot))
        if hit(*q,E)>.04: continue
        v,c=measure.strip(Va,Wa,*q,**k)
        if np.isfinite(v) and c>mincov: out.append(v)
    return np.array(out)
def rob(c): q=np.percentile(c,[15.87,50,84.13]); return q[1],(q[2]-q[0])/2
