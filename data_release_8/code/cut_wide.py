"""Peyton Survey VII, Roman: color cutouts of whole cells, and raw cutouts of the chosen galaxies.
usage: cut_pictures.py LIST.pkl OUTDIR CANDDIR THREADS   (LIST: dict cell-key -> {'prog','cell','keys':[(filter,s3key)...] (R,G,B or R,B),'gal':DataFrame,'cand':DataFrame})"""
import sys,os,io,time,pickle,re,gc,numpy as np,cv2,concurrent.futures as cf,traceback,warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code'))
import roman; from roman import *
cv2.setNumThreads(1)
L=pickle.load(open(sys.argv[1],'rb')); O=sys.argv[2]; OC=sys.argv[3]; NT=int(sys.argv[4]); os.makedirs(O,exist_ok=True); os.makedirs(OC,exist_ok=True); PX=0.055; S=192
W3={'f062':2.3,'f087':1.6,'f106':1.3,'f129':1.12,'f146':1.15,'f158':1.0,'f184':.95,'f213':.95}
def plane(k):
    for n in range(4):
        try: a,y,_=load(k); break
        except Exception as e:
            if n==3: raise
            time.sleep(2+3*n)
    return a
def cutsq(a,m,x,y,h):
    """sky-subtracted square around x,y; pixels without data become NaN"""
    x0,y0=int(round(x))-h,int(round(y))-h; t=np.full((2*h,2*h),np.nan,'f4'); xa,ya=max(0,x0),max(0,y0); xb,yb=min(a.shape[1],x0+2*h),min(a.shape[0],y0+2*h)
    if xb>xa and yb>ya: q=a[ya:yb,xa:xb].astype('f4'); q[q==0]=np.nan; t[ya-y0:yb-y0,xa-x0:xb-x0]=q-m
    return t
def one(key):
    out=f'{O}/{key}.pkl'; e=L[key]
    if os.path.exists(out): return key,-1
    I=[]
    for f,k in e['keys']:
        a=plane(k); g=a[::7,::7]; g=g[np.isfinite(g)&(g!=0)]
        if len(g)<500: continue
        m=np.median(g); s=1.4826*np.median(np.abs(g-m)); g=g[np.abs(g-m)<3*s]; m=np.median(g); s=g.std(); I.append((f,a,float(m),float(s),k))
    R=[dict(g=r['g'],h=r['h'],x=r['x'],y=r['y'],bands=[q[0] for q in I],noise=[q[3] for q in I],raw=[cutsq(q[1],q[2],r['x'],r['y'],r['h']) for q in I],keys=[q[4] for q in I]) for r in e['rows']]
    pickle.dump(R,open(out+'.t','wb'),protocol=5); os.replace(out+'.t',out); return key,len(R)
t=time.time(); n=0; keys=list(L); print('cells',len(keys),flush=True)
with cf.ThreadPoolExecutor(NT) as ex:
    fs=[ex.submit(one,k) for k in keys]
    for j,fu in enumerate(cf.as_completed(fs)):
        try: k,m=fu.result(); n+=max(m,0)
        except Exception as e: print('ERR',repr(e)[:160],flush=True); continue
        if j%25==0: print(j+1,n,round(time.time()-t),'s',flush=True)
print('DONE',n,round(time.time()-t),'s',flush=True)
