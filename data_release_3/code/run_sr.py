"""Keeps, for every place, the strongest answer of the line filter and its direction on the sky (radio, and the three optical lines)."""
import numpy as np, filfind as ff, healpy as hp; import run_fil as F
def job(a):
    i,ra0,de0=a; X,Y,A,D=ff.lonlat(ra0,de0); v,w,p=ff.radio(F.V,F.W,ra0,de0)
    if (w>0).mean()<.12: return i,None
    d,ok=ff.band(v,w); S=ff.respond(d,ok); out={'d':np.clip(d*20+100,0,255).astype(np.uint8)*ok,'s':np.clip(S.max(0)*20,0,255).astype(np.uint8),'a':S.argmax(0).astype(np.uint8)}
    for k in F.M:
        o,wo=ff.optical(F.M[k],p); do,oko=ff.band(o,wo); SO=ff.respond(do,oko); out['s_'+k]=np.clip(SO.max(0)*20,0,255).astype(np.uint8); out['a_'+k]=SO.argmax(0).astype(np.uint8)
    return i,out
