import os, time, numpy as np, pandas as pd, healpy as hp, multiprocessing as mp
import coarse, bigring
def main(procs=20,order=3):
    os.nice(5); V=np.load('.cache/coarse_V.npy').ravel(); W=np.load('.cache/coarse_W.npy').ravel(); bigring.G.update(V=V,W=W); np_=12*4**order
    have=[n for n in range(np_) if (W[n*(4096**2*12//np_):(n+1)*(4096**2*12//np_)][::97]>8).mean()>.02]; t=time.time(); R=[]
    with mp.get_context('fork').Pool(procs) as P:
        for k,r in enumerate(P.imap_unordered(bigring.job,[(n,order) for n in have],chunksize=2)): R+=r
    print(len(have),'fields',round(time.time()-t),'s',flush=True); ra=np.concatenate([r[0] for r in R]); de=np.concatenate([r[1] for r in R]); S=np.concatenate([r[2] for r in R]); C=np.concatenate([r[3] for r in R]); fld=np.concatenate([np.full(len(r[0]),r[4]) for r in R])
    # scatter of the score at each radius, field by field, so that noisy parts of the sky do not flood the list
    Z=np.full(S.shape,np.nan,np.float32); u,iv=np.unique(fld,return_inverse=True); o=np.argsort(iv,kind='stable'); st=np.searchsorted(iv[o],np.arange(len(u)+1)); g=1.4826*np.nanmedian(abs(S-np.nanmedian(S,0)),0)
    for i in range(len(u)):
        k=o[st[i]:st[i+1]]; m=np.nanmedian(S[k],0); s=1.4826*np.nanmedian(abs(S[k]-m),0); Z[k]=(S[k]-m)/np.maximum(s,.6*g)
    v=hp.ang2vec(ra,de,lonlat=True); out=[]; i,j=np.where((Z>4.5)&(S>0.004)); q=np.argsort(-Z[i,j]); i,j=i[q],j[q]; kv=np.empty((0,3)); kr=np.empty(0)
    for a,b in zip(i,j):
        if len(kr):
            d=np.degrees(np.arccos(np.clip(kv@v[a],-1,1)))*60
            if (d<np.maximum(kr,bigring.RAD[b])*.9).any(): continue
        kv=np.vstack([kv,v[a]]); kr=np.append(kr,bigring.RAD[b]); out.append((ra[a],de[a],bigring.RAD[b],Z[a,b],S[a,b],C[a,b]))
        if len(out)>=1500: break
    B=pd.DataFrame(out,columns=['ra','dec','rad_arcmin','z','s','med']); B.to_parquet('.cache/bigrings.parquet'); print('kept',len(B),'scatter by radius',g.round(4)); print(B.head(40).round(3).to_string()); return B
