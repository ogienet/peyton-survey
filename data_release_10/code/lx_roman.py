"""Peyton Survey X: squares around heavy galaxies out of Roman's mosaics (F146), into one array on disk.
usage: lx_roman.py LIST.pkl OUT.npy PART PARTS THREADS    LIST: dict with g, cell, x, y, mosaic (cell -> key), half (pixels)"""
import sys,os,time,pickle,numpy as np,concurrent.futures as cf
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code')); from roman import load
L=pickle.load(open(sys.argv[1],'rb')); OUT=sys.argv[2]; P,N,T=map(int,sys.argv[3:6]); h=L['half']; n=len(L['g'])
A=np.lib.format.open_memmap(OUT,mode='r+'); assert A.shape==(n,2*h,2*h)
cells=sorted(set(L['cell'])); cells=cells[P::N]; ix={}
for i,c in enumerate(L['cell']): ix.setdefault(c,[]).append(i)
S={}
def one(c):
    for k in range(4):
        try: a,_,_=load(L['mosaic'][c]); break
        except Exception as e:
            if k==3: raise
            time.sleep(2+3*k)
    g=a[::7,::7]; g=g[np.isfinite(g)&(g!=0)]
    if len(g)<500: return c,None
    m=np.median(g); s=1.4826*np.median(np.abs(g-m)); g=g[np.abs(g-m)<3*s]; m=np.median(g); s=float(g.std())
    for i in ix[c]:
        x0,y0=int(round(L['x'][i]))-h,int(round(L['y'][i]))-h; t=np.full((2*h,2*h),np.nan,'f4'); xa,ya=max(0,x0),max(0,y0); xb,yb=min(5000,x0+2*h),min(5000,y0+2*h)
        if xb>xa and yb>ya: q=a[ya:yb,xa:xb].astype('f4'); q[q==0]=np.nan; t[ya-y0:yb-y0,xa-x0:xb-x0]=q-m
        A[i]=t.astype('f2')
    return c,s
t0=time.time(); bad=0
with cf.ThreadPoolExecutor(T) as ex:
    F=[ex.submit(one,c) for c in cells]
    for j,f in enumerate(cf.as_completed(F)):
        try: c,s=f.result(); S[c]=s
        except Exception as e: bad+=1; print('ERR',repr(e)[:160],flush=True)
        if j%100==99: print(j+1,'of',len(cells),round(time.time()-t0),'s errors',bad,flush=True)
A.flush(); pickle.dump(S,open(f'{OUT}.noise{P}.pkl','wb')); print('DONE',len(S),bad,round(time.time()-t0),'s',flush=True)
