"""Peyton Survey VIII: gray pictures (one filter) of all galaxies in the cells of a list.
usage: rcut8.py LIST.pkl OUTDIR THREADS   (LIST: dict cell-name -> {'keys':[(filter,s3key)],'gal':DataFrame})"""
import sys,os,time,pickle,numpy as np,cv2,concurrent.futures as cf,warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code'))
from roman import load
cv2.setNumThreads(1)
PX=0.055; S=192
def gray(t,h,n):
    """t: sky-subtracted square of 2h pixels, n: noise. The same light curve as in the color pictures of round seven."""
    c=cv2.resize(np.nan_to_num(t),(S,S),interpolation=cv2.INTER_AREA if h>S/2 else cv2.INTER_CUBIC); i=np.maximum(c,1e-9); pk=np.percentile(i[S//2-12:S//2+12,S//2-12:S//2+12],90); st=max(6*n,pk/22)
    g=np.arcsinh(9.*i/st)/9.*0.42*2.2+.03; return (np.clip(np.flipud(g),0,1)*255).astype('u1')
def cutsq(a,m,x,y,h):
    x0,y0=int(round(x))-h,int(round(y))-h; t=np.full((2*h,2*h),np.nan,'f4'); xa,ya=max(0,x0),max(0,y0); xb,yb=min(a.shape[1],x0+2*h),min(a.shape[0],y0+2*h)
    if xb>xa and yb>ya: q=a[ya:yb,xa:xb].astype('f4'); q[q==0]=np.nan; t[ya-y0:yb-y0,xa-x0:xb-x0]=q-m
    return t
def half(bx,sm): return int(np.clip(max(0.72*bx,3.4*sm/PX,40),40,600))
def one(key):
    out=f'{O}/{key}.pkl'; e=L[key]
    if os.path.exists(out): return -1
    f,k=e['keys'][0]
    for n in range(4):
        try: a,y,_=load(k); break
        except Exception as x:
            if n==3: raise
            time.sleep(2+3*n)
    g=a[::7,::7]; g=g[np.isfinite(g)&(g!=0)]; R=[]
    if len(g)>=500:
        m=np.median(g); s=1.4826*np.median(np.abs(g-m)); g=g[np.abs(g-m)<3*s]; m=float(np.median(g)); s=float(g.std())
        for r in e['gal'].itertuples():
            h=half(max(r.bbox_xmax-r.bbox_xmin,r.bbox_ymax-r.bbox_ymin),r.semimajor); t=cutsq(a,m,r.x_centroid,r.y_centroid,h)
            if np.isnan(t).mean()>.12: continue
            ok,b=cv2.imencode('.jpg',gray(t,h,s),[1,90]); R.append((int(r.Index),h,b.tobytes()))
    pickle.dump(R,open(out+'.t','wb')); os.replace(out+'.t',out); return len(R)
if __name__=='__main__':
    L=pickle.load(open(sys.argv[1],'rb')); O=sys.argv[2]; NT=int(sys.argv[3]); os.makedirs(O,exist_ok=True)
    t=time.time(); n=0; keys=list(L); print('cells',len(keys),flush=True)
    with cf.ThreadPoolExecutor(NT) as ex:
        fs=[ex.submit(one,k) for k in keys]
        for j,fu in enumerate(cf.as_completed(fs)):
            try: n+=max(fu.result(),0)
            except Exception as e: print('ERR',repr(e)[:160],flush=True); continue
            if j%50==49: print(j+1,n,round(time.time()-t),'s',flush=True)
    print('DONE',n,round(time.time()-t),'s',flush=True)
