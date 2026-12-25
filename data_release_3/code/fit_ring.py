"""Trains and tests the ring detector."""
import os,sys,time,numpy as np,pandas as pd,torch,torch.nn.functional as F; sys.path.insert(0,os.getcwd()); import train_ring as T, ringnet as R
def load(nf=1500):
    t,ra,de=T.pick(nf); L,H=T.fields(t,ra,de,jobs=10); G=pd.read_parquet('.cache/glows_known.parquet',columns=['ra','dec','tile']); by={k:v for k,v in G.groupby('tile')}
    def gp(idx):
        g=[]
        for i,k in enumerate(idx):
            if t[k] in by: s=by[t[k]]; r,c=T.gnomon(s.ra.values,s.dec.values,ra[k],de[k],L.shape[1]); g+=[(i,a,b) for a,b in zip(r,c)]
        return np.array(g)
    n=nf-140; return L,H,np.arange(n),np.arange(n,nf),gp(np.arange(n)),gp(np.arange(n,nf))
def fit(D,steps=6000,w=32,seed=0,bs=48,hook=None,log=1000):
    torch.manual_seed(seed); np.random.seed(seed); net=R.Net(w).cuda().to(memory_format=torch.channels_last); opt=torch.optim.AdamW(net.parameters(),2e-3,weight_decay=1e-3); sch=torch.optim.lr_scheduler.OneCycleLR(opt,3e-3,total_steps=steps,pct_start=.08); ema=R.Net(w).cuda(); ema.load_state_dict(net.state_dict()); run=0; t0=time.time()
    for s in range(steps):
        sc=int(np.random.choice([1,2,4],p=[.7,.2,.1]))
        with torch.no_grad():
            x,TT,_=R.batch(D,bs if sc<4 else bs//2,128,sc)
            if hook is not None and sc==1: x,TT=hook(x,TT,D)
        with torch.amp.autocast('cuda',dtype=torch.bfloat16): o=net(x.to(memory_format=torch.channels_last))
        l=R.loss(o.float(),TT); opt.zero_grad(set_to_none=True); l.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(),5.); opt.step(); sch.step()
        with torch.no_grad():
            run=.98*run+.02*float(l.detach()) if s else float(l.detach()); d=min(.999,(s+1)/(s+10))
            for a,b in zip(ema.parameters(),net.parameters()): a.mul_(d).add_(b,alpha=1-d)
        if s%log==0: print(s,'loss',round(run,3),round(time.time()-t0),'s',flush=True)
    return ema.eval()
@torch.no_grad()
def infer(net,Lb,Hb,sc=1,bs=4):
    out=[]
    for i in range(0,len(Lb),bs):
        lb=torch.as_tensor(Lb[i:i+bs]).cuda(); hb=torch.as_tensor(Hb[i:i+bs]).cuda(); e=lb==0; l=R.lut(lb).masked_fill(e,0); h=R.lut(hb).masked_fill(hb==0,0)
        if sc>1: l,e2=R.pool(l,e,sc); h,_=R.pool(h,e,sc); e=e2
        ml,sl=R.stats(l,e); mh,sh=R.stats(h,e); x=R.prep(l-ml[:,None,None],h-mh[:,None,None],sl,sh,e)
        with torch.amp.autocast('cuda',dtype=torch.bfloat16): o=net(x)
        out.append(torch.sigmoid(o.float()).cpu().numpy())
    return np.concatenate(out)
def report(net,L,H,va,V,KL,KH,qs=(.05,.1,.2,.3,.5)):
    res={}
    for sc in (1,2):
        p=torch.as_tensor(infer(net,L[va],H[va],sc)); m=F.max_pool2d(p[:,None],9,1,4)[:,0]; pk=p[(p==m)&(p>.02)].numpy(); cov=(L[va]>0).sum()*(6/3600)**2; print('scale',sc,'per square degree, no fakes:',{q:round(float((pk>q).sum()/cov),3) for q in qs},flush=True)
        for a in (2,3,5,10,30):
            g=[]
            with torch.no_grad():
                for _ in range(4):
                    x,TT,info=R.batch(V,64,128,sc,snr=torch.full((64,),float(a),device='cuda'),only=0,off=.25); o=torch.sigmoid(net(x).float()); cx,cy,on,k=info[0]; j=((cx/2+31.5).round().long().clamp(3,60)); i=((cy/2+31.5).round().long().clamp(3,60)); g.append(torch.stack([o[q,i[q]-3:i[q]+4,j[q]-3:j[q]+4].max() for q in range(64)]))
            g=torch.cat(g).cpu().numpy(); print('   edge',a,'x noise, fakes found:',{q:round(float((g>q).mean()),2) for q in (.1,.3,.5)},flush=True)
        q=infer(net,KL,KH,sc); N=q.shape[1]; c=N//2; w=6 if sc==1 else 4; v=q[:,c-w:c+w,c-w:c+w].max((1,2)); res[sc]=v; print('   known rings',[(f'{a:.0f}{b:+.0f}',round(float(x),2)) for x,(a,b) in zip(v,T.RINGS)],flush=True)
    return res
def known(): r0=np.array([a for a,b in T.RINGS]); d0=np.array([b for a,b in T.RINGS]); return T.fields(np.arange(len(r0)),r0,d0,24.,8)
