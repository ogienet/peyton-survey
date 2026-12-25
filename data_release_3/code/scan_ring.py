"""Runs a trained ring detector over every LoTSS DR3 tile, a few hundred at a time, at three sizes (rings of about 0.7 to 3, 1.4 to 6 and 3 to 11 arcmin across)."""
import os,sys,time; sys.path.insert(0,os.getcwd()); import fit_ring as Q,ringnet as R,train_ring as T,torch,numpy as np,pandas as pd,torch.nn.functional as F
from concurrent.futures import ProcessPoolExecutor
def scan(weights,out_path,B=192,procs=6,size=89.6,pmin=.08):
    net=R.Net(32).cuda(); net.load_state_dict(torch.load(weights)); net.eval(); t,ra,de=T.tiles(); hp=T.hp; out=[]; t0=time.time(); pos={int(n):i for i,n in enumerate(t)}
    with ProcessPoolExecutor(procs) as ex:
        for s in range(0,len(t),B):
            X=list(ex.map(T.one,[(int(a),float(b),float(c),size) for a,b,c in zip(t[s:s+B],ra[s:s+B],de[s:s+B])],chunksize=4)); L=np.stack([x[1] for x in X]); H=np.stack([x[2] for x in X]); idx=[x[0] for x in X]; del X
            for sc in (1,2,4):
                p=torch.as_tensor(Q.infer(net,L,H,sc,4)); m=F.max_pool2d(p[:,None],9,1,4)[:,0]; k=((p==m)&(p>pmin)).nonzero().numpy(); N=L.shape[1]
                for i,r,c in k:
                    j=pos[int(idx[i])]; a,d=T.sky((r+.5)*2*sc-.5,(c+.5)*2*sc-.5,ra[j],de[j],N)
                    if hp.ang2pix(64,a,d,nest=True,lonlat=True)==idx[i]: out.append((float(a),float(d),sc,float(p[i,r,c]),int(idx[i])))
            del L,H,p,m
            if (s//B)%15==14: print(s+B,len(out),round(time.time()-t0),'s',flush=True); pd.DataFrame(out,columns=['ra','dec','scale','p','tile']).to_parquet(out_path)
    D=pd.DataFrame(out,columns=['ra','dec','scale','p','tile']); D.to_parquet(out_path); print('all',len(D),{q:[(int(((D.p>q)&(D.scale==s)).sum())) for s in (1,2,4)] for q in (.1,.2,.3,.5,.7)},round(time.time()-t0),'s'); return D
