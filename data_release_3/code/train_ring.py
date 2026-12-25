"""Reads real sky pictures for training, away from every known ring, and trains the ring detector."""
import os,sys,time,numpy as np,pandas as pd; sys.path.insert(0,os.getcwd()); import rlib
from concurrent.futures import ProcessPoolExecutor
rlib.OFFLINE=True; hp=rlib.hp
RINGS=[(4.118,24.436),(50.039,16.176),(51.210,83.367),(120.265,55.740),(125.924,62.273),(126.260,61.544),(131.784,70.369),(145.213,60.480),(173.740,66.716),(177.585,24.821),(185.544,64.611),(198.446,50.055),(219.081,48.536),(224.557,45.568),(239.971,27.577),(242.141,61.399),(248.434,14.699),(238.853,27.443),(186.594,64.106),(215.017,62.288),(135.5239,45.5684)]
def sep(r1,d1,r2,d2): a,b,c,d=[np.radians(np.asarray(x,float)) for x in (r1,d1,r2,d2)]; return np.degrees(np.arccos(np.clip(np.sin(b)*np.sin(d)+np.cos(b)*np.cos(d)*np.cos(a-c),-1,1)))
def one(a):
    n,ra,de,size=a; rlib.OFFLINE=True; L,H=rlib.fields2(ra,de,size,6.0); return n,L,H
def tiles(): t=np.load('.cache/tiles_low6.npy'); ra,de=hp.pix2ang(64,t,nest=True,lonlat=True); return t,ra,de
def pick(nf=1400,seed=7):
    t,ra,de=tiles(); far=np.min([sep(ra,de,a,b) for a,b in RINGS],0)>1.6; i=np.random.default_rng(seed).permutation(np.nonzero(far)[0])[:nf]; return t[i],ra[i],de[i]
def fields(t,ra,de,size=96.,jobs=20):
    with ProcessPoolExecutor(jobs) as ex: r=list(ex.map(one,[(int(a),float(b),float(c),size) for a,b,c in zip(t,ra,de)],chunksize=4))
    return np.stack([x[1] for x in r]),np.stack([x[2] for x in r])
def gnomon(ra,de,ra0,de0,N,px=6.0):
    a,d,a0,d0=[np.radians(x) for x in (ra,de,ra0,de0)]; c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0); X=np.degrees(np.cos(d)*np.sin(a-a0)/c); Y=np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)
    return (N-1)/2+Y*3600/px,(N-1)/2-X*3600/px
def sky(row,col,ra0,de0,N,px=6.0):
    X=-(col-(N-1)/2)*px/3600; Y=(row-(N-1)/2)*px/3600; q,p=np.radians(X),np.radians(Y); D0=np.radians(de0); dn=np.cos(D0)-p*np.sin(D0); return np.degrees(np.radians(ra0)+np.arctan2(q,dn))%360,np.degrees(np.arctan2(np.sin(D0)+p*np.cos(D0),np.hypot(q,dn)))
