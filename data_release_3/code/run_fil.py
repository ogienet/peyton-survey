"""Runs the finder over the whole LoTSS DR3 sky in overlapping fields. Test of chance: the optical map of each field mirrored left to right."""
import os,sys,time,numpy as np,pandas as pd; sys.path.insert(0,os.getcwd()); import filfind as ff
from concurrent.futures import ProcessPoolExecutor; V=W=M=None
def init():
    global V,W,M; V=np.load(ff.C+'coarse_V.npy',mmap_mode='r').reshape(-1); W=np.load(ff.C+'coarse_W.npy',mmap_mode='r').reshape(-1); M={k:np.load(ff.C+f'nsns_{k}_o12.npy',mmap_mode='r').reshape(-1) for k in ('oiii','halpha','sii')}
def field(a):
    i,ra0,de0=a; X,Y,A,D=ff.lonlat(ra0,de0); v,w,p=ff.radio(V,W,ra0,de0)
    if (w>0).mean()<.12: return [],[],[]
    d,ok=ff.band(v,w); SR=ff.respond(d,ok); lone=[(*x,i) for x in ff.peaks(SR,4.6,X,Y,A,D)]; hit=[]; nul=[]; mir=(-np.arange(ff.NA))%ff.NA; S2=[]
    for k in M:
        o,wo=ff.optical(M[k],p); do,oko=ff.band(o,wo); SO=ff.respond(do,oko); hit+=[(k,*x,i) for x in ff.peaks(ff.pair(SR,SO),3.7,X,Y,A,D,(SR,SO))]; nul+=[(k,*x,i) for x in ff.peaks(ff.pair(SR,SO[:,:,::-1][mir]),3.7,X,Y,A,D)]
    return lone,hit,nul
def centers(step=11.):
    out=[]; de=-4.
    while de<=90.5:
        d=min(de,89.); n=max(1,int(np.ceil(360*np.cos(np.radians(max(d-step/2,0) if d>60 else d))/step))); out+=[(360*(j+.5*(int(de/step)%2))/n%360,d) for j in range(n)]; de+=step
    return [(i,*x) for i,x in enumerate(out)]
