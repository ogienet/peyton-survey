"""Peyton Survey X: the same squares out of Euclid's visible-light mosaics, on the pixel grid of Roman's, into one array on disk.
usage: lx_euclid.py LIST.pkl OUT.npy PART PARTS THREADS"""
import sys,os,json,re,time,pickle,threading,numpy as np,cv2,concurrent.futures as cf
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code')); from pslib import s3get
cv2.setNumThreads(1); EB='nasa-irsa-euclid-dr1'; PXA=.055
T=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_8','code','euclid_tiles.json'))); K=[k for k in T if T[k]['w'][0] is not None]; C=np.array([T[k]['w'][:4] for k in K]); r0,d0=np.radians(C[:,0]),np.radians(C[:,1]); V=np.column_stack([np.cos(d0)*np.cos(r0),np.cos(d0)*np.sin(r0),np.sin(d0)])
def pix(j,ra,de):
    w=T[K[j]]['w']; a,b,a0,b0=map(np.radians,(ra,de,w[0],w[1])); c=np.sin(b0)*np.sin(b)+np.cos(b0)*np.cos(b)*np.cos(a-a0); xi=np.degrees(np.cos(b)*np.sin(a-a0)/c); et=np.degrees((np.cos(b0)*np.sin(b)-np.sin(b0)*np.cos(b)*np.cos(a-a0))/c)
    m=np.array([[w[4] if w[4] is not None else w[8],w[5] or 0.],[w[6] or 0.,w[7] if w[7] is not None else w[9]]]); p=np.linalg.solve(m,np.array([xi,et]).reshape(2,-1)); return p[0]+w[2]-1,p[1]+w[3]-1
L=pickle.load(open(sys.argv[1],'rb')); OUT=sys.argv[2]; P,N,TH=map(int,sys.argv[3:6]); h=L['half']; n=len(L['g']); A=np.lib.format.open_memmap(OUT,mode='r+'); assert A.shape==(n,2*h,2*h)
ra=np.asarray(L['ra']); de=np.asarray(L['dec']); u=np.column_stack([np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))])
near=np.argsort(-(u@V.T),axis=1)[:,:6]; bm=np.full(n,-1e9); bj=np.full(n,-1); bx=np.zeros(n); by=np.zeros(n)
for q in range(near.shape[1]):
    for j in np.unique(near[:,q]):
        s=np.where(near[:,q]==j)[0]; x,y=pix(j,ra[s],de[s]); w=T[K[j]]['w']; m=np.minimum.reduce([x,y,w[10]-1-x,w[11]-1-y]); b=m>bm[s]; bm[s[b]]=m[b]; bj[s[b]]=j; bx[s[b]]=x[b]; by[s[b]]=y[b]
hv=int(np.ceil(h*PXA/.1*1.45))+6; jobs=[]
for j in np.unique(bj[bm>10]):
    s=np.where((bj==j)&(bm>10))[0]; s=s[np.argsort(by[s])]; cur=[]
    for i in s:
        if cur and by[i]-by[cur[0]]>900: jobs.append((j,cur)); cur=[]
        cur.append(i)
    if cur: jobs.append((j,cur))
jobs=jobs[P::N]; HD={}; LK=threading.Lock(); S={}
def zp(j):
    k=T[K[j]]['VIS']
    with LK:
        if k not in HD:
            q=s3get(EB,k,(0,14399)).decode('latin1'); m=re.search(r'MAGZERO\s*=\s*([-+.\dEe]+)',q); HD[k]=float(m[1]) if m else 24.5
    return HD[k]
def one(job):
    j,s=job; t=T[K[j]]; W_,M=int(t['w'][10]),int(t['w'][11]); off=t['off']; ya=max(0,int(by[s[0]])-hv-1); yb=min(M,int(by[s[-1]])+hv+2); f=10**(-.4*(zp(j)-23.9))*100*.0425451   # MJy/sr
    b=s3get(EB,t['VIS'],(off+4*W_*ya,off+4*W_*yb-1)); a=np.frombuffer(b[:len(b)//4*4],'>f4').reshape(-1,W_); out=[]
    for i in s:
        x,y=bx[i],by[i]; x0,y0=int(round(x))-hv,int(round(y))-hv; q=np.full((2*hv,2*hv),np.nan,'f4'); xa,xb=max(0,x0),min(W_,x0+2*hv); y1,y2=max(ya,y0),min(yb,y0+2*hv)
        if xb<=xa or y2<=y1: continue
        q[y1-y0:y2-y0,xa-x0:xb-x0]=a[y1-ya:y2-ya,xa:xb]; q=np.where(np.isfinite(q)&(q!=0),q,np.nan)*f; e=q[np.isfinite(q)]
        if e.size<300: continue
        m=np.median(e); sg=1.4826*np.median(np.abs(e-m)); e=e[np.abs(e-m)<3*sg]; m=np.median(e); sg=float(e.std())
        cd=np.cos(np.radians(de[i])); xe,ye=pix(j,ra[i]+10/3600/cd,de[i]); xn,yn=pix(j,ra[i],de[i]+10/3600); Q=np.array([[(xe[0]-x)/10,(xn[0]-x)/10],[(ye[0]-y)/10,(yn[0]-y)/10]]); B=Q@np.linalg.inv(np.array(L['J'][L['cell'][i]]))*PXA
        uu=np.arange(2*h)+int(round(L['x'][i]))-h-L['x'][i]; vv=np.arange(2*h)+int(round(L['y'][i]))-h-L['y'][i]; U,Z=np.meshgrid(uu,vv); mx=(B[0,0]*U+B[0,1]*Z+x-x0).astype('f4'); my=(B[1,0]*U+B[1,1]*Z+y-y0).astype('f4')
        r=cv2.remap(np.nan_to_num(q-m).astype('f4'),mx,my,cv2.INTER_CUBIC,borderMode=cv2.BORDER_CONSTANT,borderValue=0); z=cv2.remap(np.isnan(q).astype('f4'),mx,my,cv2.INTER_NEAREST,borderMode=cv2.BORDER_CONSTANT,borderValue=1)>.5; r[z]=np.nan; A[i]=r.astype('f2'); out.append((int(i),sg,K[j]))
    return out
t0=time.time(); bad=0; done=0; print(len(jobs),'bands',flush=True)
with cf.ThreadPoolExecutor(TH) as ex:
    F=[ex.submit(one,q) for q in jobs]
    for k,f in enumerate(cf.as_completed(F)):
        try:
            for i,sg,tl in f.result(): S[i]=(sg,tl); done+=1
        except Exception as e: bad+=1; print('ERR',repr(e)[:160],flush=True)
        if k%40==39: print(k+1,'of',len(jobs),done,round(time.time()-t0),'s errors',bad,flush=True)
A.flush(); pickle.dump(S,open(f'{OUT}.noise{P}.pkl','wb')); print('DONE',done,bad,round(time.time()-t0),'s',flush=True)
