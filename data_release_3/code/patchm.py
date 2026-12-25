"""Brightness of every marked pixel of the AI glow map (order 14, 12.9 arcsec) in the 20 and 6 arcsec preview pictures."""
import os, io, numpy as np, rlib
from PIL import Image
SI=rlib.sub_index().ravel()
def nested(which,n):
    p=f'{rlib.CACHE}/hips/{which}/N6/{n}.jpg'
    if not os.path.exists(p) or os.path.getsize(p)==0: return None
    a=np.asarray(Image.open(p).convert('L'))[::-1].ravel(); o=np.empty(512*512,np.uint8); o[SI]=a; return o
def one(a):
    n,sub=a                                   # sub: order-14 pixel numbers inside the order-6 tile
    r=np.full((len(sub),6),np.nan,np.float32)
    for j,w in enumerate(('low','high')):
        o=nested(w,n)
        if o is None: continue
        v=o.reshape(-1,4).astype(np.float32)/255*1.7-.5; u=v[sub]; r[:,3*j]=u.mean(1); r[:,3*j+1]=u.max(1)
        # local noise: 16 by 16 blocks of the tile, each 64 by 64 cells of 6.4 arcsec in nested order
        b=v.reshape(-1,1024*4)[:, ::7] if False else v.reshape(64,-1); q=np.percentile(b,[16,50],axis=1); s=np.maximum(q[1]-q[0],.012); r[:,3*j+2]=s[sub//1024]
    return n,r
