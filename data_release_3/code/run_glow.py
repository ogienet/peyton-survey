import os, sys, time, numpy as np, pandas as pd, multiprocessing as mp
os.environ['OMP_NUM_THREADS']='1'
import rlib, glowfind; rlib.OFFLINE=True
def main(which,procs,tag):
    os.nice(8); T=np.load(which); t=time.time(); out=[];err=[]
    with mp.get_context('fork').Pool(procs,maxtasksperchild=400) as P:
        for k,(n,o,e) in enumerate(P.imap_unordered(glowfind.job,T.tolist(),chunksize=8)):
            out+=o
            if e: err.append((n,e))
            if k%2000==0: s=f'{k} of {len(T)} tiles, {len(out)} glows, {time.time()-t:.0f} s, errors {len(err)}'; print(s,flush=True); open('.cache/glow_progress.txt','w').write(s)
    B=pd.DataFrame(out,columns=glowfind.COL); B.to_parquet(f'.cache/glows_{tag}.parquet'); print('DONE',len(B),'glows',round(time.time()-t),'s',err[:5]); return B
