# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""Peyton Survey II, Euclid: visible-light cutouts of the chosen galaxies. usage: cut.py chosen.parquet out part/of"""
import sys,os,json,time,pickle,numpy as np,cv2,pandas as pd,concurrent.futures as cf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); D=os.environ.get('PEYTON_WORK','working_data')+'/euclid'; os.makedirs(D,exist_ok=True); from pslib import *; cv2.setNumThreads(1)
EB='nasa-irsa-euclid-dr1'; N=19200; S=224
T=json.load(open(D+'/tiles.json')); K=[k for k in T if T[k]['w'][0] is not None]; C=np.array([T[k]['w'][:4] for k in K]); r0,d0=np.radians(C[:,0]),np.radians(C[:,1]); V=np.column_stack([np.cos(d0)*np.cos(r0),np.cos(d0)*np.sin(r0),np.sin(d0)])
def pix(j,ra,de):
    w=T[K[j]]['w']; a,b,a0,b0=map(np.radians,(ra,de,w[0],w[1])); c=np.sin(b0)*np.sin(b)+np.cos(b0)*np.cos(b)*np.cos(a-a0); xi=np.degrees(np.cos(b)*np.sin(a-a0)/c); et=np.degrees((np.cos(b0)*np.sin(b)-np.sin(b0)*np.cos(b)*np.cos(a-a0))/c)
    m=np.array([[w[4] if w[4] is not None else w[8],w[5] or 0.],[w[6] or 0.,w[7] if w[7] is not None else w[9]]]); p=np.linalg.solve(m,[xi,et]); return p[0]+w[2]-1,p[1]+w[3]-1
def where(ra,de):
    v=np.array([np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))]); o=np.argsort(-(V@v))[:6]; best=None
    for j in o:
        x,y=pix(j,ra,de); w=T[K[j]]['w']; m=min(x,y,w[10]-1-x,w[11]-1-y)
        if m>45 and (best is None or m>best[0]): best=(m,j,x,y)
    return best
def grab(key,off,x,y,h,N,M):
    x0,y0=int(round(x))-h,int(round(y))-h; ya,yb=max(0,y0),min(M,y0+2*h); xa,xb=max(0,x0),min(N,x0+2*h); b=s3get(EB,key,(off+4*N*ya+4*xa,off+4*N*(yb-1)+4*xb-1)); n=len(b)//4; f=np.frombuffer(b[:n*4],'>f4'); t=np.full((2*h,2*h),np.nan,'f4')
    for i in range(yb-ya): t[ya-y0+i,xa-x0:xb-x0]=f[i*N:i*N+(xb-xa)]
    return t
def render(t,s,h):
    C_=cv2.resize(t,(S,S),interpolation=cv2.INTER_AREA if h>S/2 else cv2.INTER_CUBIC); c=S//2; pk=np.percentile(C_[c-14:c+14,c-14:c+14],90); st=max(5*s,pk/22); Q_=9.; v=np.arcsinh(Q_*np.maximum(C_,0)/st)/Q_*0.42*2.2+.03; return (np.clip(np.flipud(v),0,1)*255).astype('u1')
def safe(r):
    try: return one(r)
    except Exception as e: print(repr(e)[:120],flush=True); return 'ERR'
def one(r):
    b=where(r.ra_from_object_id,r.dec_from_object_id)
    if b is None: return None
    _,j,x,y=b; h=int(np.clip(5.2*r.flux_radius,42,260)); t=grab(T[K[j]]['VIS'],T[K[j]]['off'],x,y,h,int(T[K[j]]['w'][10]),int(T[K[j]]['w'][11])); bad=float(np.mean(~np.isfinite(t)|(t==0))); t=np.nan_to_num(t); e=np.concatenate([t[:6].ravel(),t[-6:].ravel(),t[:,:6].ravel(),t[:,-6:].ravel()]); e=e[e!=0]
    if e.size<50 or bad>.2: return None
    m=np.median(e); s=1.4826*np.median(np.abs(e-m)); im=render(t-m,s,h); ok,q=cv2.imencode('.jpg',im,[1,90]); return dict(object_id=int(r.object_id),ra=r.ra_from_object_id,dec=r.dec_from_object_id,tile=K[j],x=x,y=y,half=h,noise=float(s),jpg=q.tobytes())
if __name__=='__main__':
    L=pd.read_parquet(sys.argv[1]); out=sys.argv[2]; a,n=[int(v) for v in sys.argv[3].split('/')]; os.makedirs(out,exist_ok=True); L=L.iloc[a::n]; t=time.time(); R=[];miss=0;bad=0
    with cf.ThreadPoolExecutor(12) as ex:
        F=[]; it=L.itertuples(index=False)
        for k,d in enumerate(ex.map(safe,it)):
            if d=='ERR': bad+=1
            elif d is None: miss+=1
            else: R.append(d)
            if k%500==499: print(a,k+1,len(L),len(R),'no picture',miss,'errors',bad,round(time.time()-t),'s',flush=True); pickle.dump(R,open(f'{out}/{a}.pkl','wb'))
    pickle.dump(R,open(f'{out}/{a}.pkl','wb')); print('DONE',a,len(R),miss,bad,round(time.time()-t),'s',flush=True)
