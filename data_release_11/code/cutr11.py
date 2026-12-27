"""Peyton Survey, round eleven: Roman's F146 mosaics around a list of places.
usage: cutr11.py LIST.pkl OUT.pkl THREADS HALF   (LIST: DataFrame id, cell, x, y; HALF: half width in pixels of 0.055 arcsec)"""
import sys,os,time,pickle,numpy as np,concurrent.futures as cf
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code')); from roman import load
KEY=pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'keys.pkl'),'rb'))
def one(g):
    c,d=g
    for n in range(4):
        try: a,y,_=load(KEY[c]); break
        except Exception as e:
            if n==3: return [(i,None) for i in d.id]
            time.sleep(2+2*n)
    s=a[::7,::7]; s=s[np.isfinite(s)&(s!=0)]; m=np.median(s); sg=1.4826*np.median(np.abs(s-m)); s=s[np.abs(s-m)<3*sg]; m=float(np.median(s)); sg=float(s.std()); R=[]
    for r in d.itertuples():
        xi,yi=int(round(r.x)),int(round(r.y)); q=np.full((2*H+1,2*H+1),np.nan,'f4'); ya,yb=max(0,yi-H),min(5000,yi+H+1); xa,xb=max(0,xi-H),min(5000,xi+H+1)
        if yb>ya and xb>xa: t=a[ya:yb,xa:xb].astype('f4'); t[t==0]=np.nan; q[ya-yi+H:yb-yi+H,xa-xi+H:xb-xi+H]=t-m
        R.append((r.id,dict(F146=q,fx=r.x-xi,fy=r.y-yi,noise=sg,sky=m)))
    return R
if __name__=='__main__':
    L=pickle.load(open(sys.argv[1],'rb')); H=int(sys.argv[4]); O={}; t=time.time()
    if os.path.exists(sys.argv[2]): O=pickle.load(open(sys.argv[2],'rb')); L=L[~L.id.isin(list(O))]
    G=list(L.groupby('cell')); print(len(L),'places in',len(G),'cells',flush=True)
    with cf.ThreadPoolExecutor(int(sys.argv[3])) as ex:
        for n,R in enumerate(ex.map(one,G)):
            for i,o in R: O[i]=o
            if n%50==49: print(n+1,'of',len(G),round(time.time()-t),'s',flush=True)
    pickle.dump(O,open(sys.argv[2]+'.t','wb'),protocol=5); os.replace(sys.argv[2]+'.t',sys.argv[2]); print('DONE',len(O),'missing',sum(v is None for v in O.values()),round(time.time()-t),'s',flush=True)
