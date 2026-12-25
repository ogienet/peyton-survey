"""Peyton Survey, Roman lane: colour cutouts of every resolved galaxy in a field. usage: cut.py PROG R,G,B minarea maxmag"""
import sys,os,io,time,pickle,numpy as np,cv2,pandas as pd,concurrent.futures as cf,traceback
D=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,D+'/../lib')
import roman; from roman import *; import pyarrow.parquet as pq
pr,FL,ma,mm=sys.argv[1],sys.argv[2].split(','),float(sys.argv[3]),float(sys.argv[4]); part=[int(v) for v in sys.argv[5].split('/')] if len(sys.argv)>5 else (0,1)
O=f'{D}/cut_{pr}'; os.makedirs(O,exist_ok=True); PX=0.055; S=192
P,K,_=s3list('stpubdata',f'roman/public/{pr}/L3/'); M={}
for k,s in K:
    if k.endswith('_coadd.asdf'):
        a=k.split('/')[-1].split('_'); M.setdefault(a[3],{}).setdefault(a[4],[]).append((s,a[2],k))
cells=sorted(c for c in M if all(f in M[c] for f in FL))[part[0]::part[1]]; print(pr,'cells',len(cells),flush=True)
W3={'f062':2.3,'f087':1.6,'f106':1.3,'f129':1.12,'f146':1.15,'f158':1.0,'f184':.95,'f213':.95}
def one(c):
    out=f'{O}/{c}.pkl'
    if os.path.exists(out): return c,-1
    best={f:max(M[c][f]) for f in FL}
    if best[FL[0]][0]<3e7: pickle.dump([],open(out,'wb')); return c,0
    q=pq.read_table(io.BytesIO(s3get('stpubdata',f'roman/public/{pr}/L4/r0{pr}_p_{best[FL[0]][1]}_{c}_{FL[0]}_cat.parquet')),columns=['label','ra','dec','x_centroid','y_centroid','segment_area','semimajor','semiminor','ellipticity','orientation_sky','kron_abmag','fluxfrac_radius_50','is_extended','bbox_xmin','bbox_xmax','bbox_ymin','bbox_ymax','warning_flags','aper02_flux','aper08_flux','sharpness','roundness1']).to_pandas()
    q=q[(q.is_extended==True)&(q.segment_area>ma)&(q.kron_abmag<mm)]
    if not len(q): pickle.dump([],open(out,'wb')); return c,0
    I=[]
    for f in FL:
        a,y,_=load(best[f][2]); a=np.nan_to_num(a.astype('f4')); g=a[::7,::7]; g=g[g!=0]; m=np.median(g); s=1.4826*np.median(np.abs(g-m)); g=g[np.abs(g-m)<3*s]; m=np.median(g); s=g.std(); z=a==0; a=(a-m)*W3[f]; a[z]=np.nan; I.append((a,s*W3[f]))
    R=[]
    for r in q.itertuples():
        x,y=r.x_centroid,r.y_centroid; bx=max(r.bbox_xmax-r.bbox_xmin,r.bbox_ymax-r.bbox_ymin); h=int(np.clip(max(0.75*bx,3.2*r.semimajor/PX,48),48,700))
        x0,y0=int(round(x))-h,int(round(y))-h; 
        T=[]; bad=False
        for a,s in I:
            t=np.full((2*h,2*h),np.nan,'f4'); xa,ya=max(0,x0),max(0,y0); xb,yb=min(5000,x0+2*h),min(5000,y0+2*h)
            t[ya-y0:yb-y0,xa-x0:xb-x0]=a[ya:yb,xa:xb]; 
            if np.isnan(t).mean()>.12: bad=True; break
            T.append(np.nan_to_num(t))
        if bad: continue
        C=np.stack([cv2.resize(t,(S,S),interpolation=cv2.INTER_AREA if h>S/2 else cv2.INTER_CUBIC) for t in T],-1)
        i=np.maximum(C.mean(-1),1e-9); n=np.mean([s for _,s in I]); pk=np.percentile(i[S//2-12:S//2+12,S//2-12:S//2+12],90); Q=9.; st=max(6*n,pk/22)
        f=np.arcsinh(Q*i/st)/Q/i*0.42; rgb=np.clip(C*f[...,None]*2.2+.03,0,None); mx=rgb.max(-1,keepdims=True); rgb=np.where(mx>1,rgb/mx,rgb)
        rgb=np.flipud(rgb) # north up
        ok,b=cv2.imencode('.jpg',(rgb[...,::-1]*255).astype('u1'),[1,90])
        d=r._asdict(); d.pop('Index'); d.update(cell=c,half=h,prog=pr,jpg=b.tobytes()); R.append(d)
    pickle.dump(R,open(out+'.t','wb')); os.replace(out+'.t',out); return c,len(R)
t=time.time(); n=0
with cf.ThreadPoolExecutor(3) as ex:
    for k,fu in enumerate(cf.as_completed([ex.submit(one,c) for c in cells])):
        try: c,m=fu.result(); n+=max(m,0)
        except Exception as e: print('ERR',repr(e)[:200],flush=True); traceback.print_exc(limit=2); continue
        if k%10==0: print(k+1,n,round(time.time()-t),'s',flush=True)
print('DONE',n,round(time.time()-t),'s',flush=True)
