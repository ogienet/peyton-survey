"""Peyton Survey X: features of all galaxies (mode real) or of made-up lenses put into them (mode sim).
usage: lx_run.py real|sim PART PARTS OUT.pkl"""
import os,sys,time,pickle,numpy as np,pandas as pd,cv2,onnxruntime as ort
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),''); sys.path.insert(0,D); import lxlib as lx,lxsim as ls
mode,P,N,OUT=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; EMB=len(sys.argv)>5 and 'emb' in sys.argv[5]; SET=sys.argv[6] if len(sys.argv)>6 else ''; lx.setblur(.55,0.); FWV,FWR=.203,.189
L=pickle.load(open(D+f'run{SET}.pkl','rb')); R=np.load(D+f'r{SET}.npy',mmap_mode='r'); V=np.load(D+f'v{SET}.npy',mmap_mode='r')
so=ort.SessionOptions(); so.intra_op_num_threads=1; so.inter_op_num_threads=1; NET=ort.InferenceSession(D+'nano160.onnx',so,providers=['CPUExecutionProvider']); MM=np.array([.485,.456,.406],'f4').reshape(1,3,1,1); DD=np.array([.229,.224,.225],'f4').reshape(1,3,1,1)
def nois(a):
    e=np.concatenate([a[:16].ravel(),a[-16:].ravel(),a[16:-16,:16].ravel(),a[16:-16,-16:].ravel()]).astype('f4'); e=e[np.isfinite(e)&(e!=0)]
    if len(e)<200: return np.nan
    m=np.median(e); return float(1.4826*np.median(m-e[e<m]))
def sc(a,lo=-3.,hi=15.): z=np.clip((a-lo)/(hi-lo),0,1)*5; return np.arcsinh(z)/np.arcsinh(5.)
def stamp(d,w=48):
    x0,y0=int(round(d['x0'])),int(round(d['y0'])); s=(slice(max(0,y0-w),y0+w),slice(max(0,x0-w),x0+w)); g=d['sg'][s]; ok=(d['r'][s]<66)&~d['bad'][s]; q=cv2.GaussianBlur(d['Rres'],(0,0),.8)[s]*max(d['a0'],.03)/g; v=cv2.GaussianBlur(np.nan_to_num(d['Vres']),(0,0),.8)[s]/g
    return np.stack([cv2.resize((sc(k)*ok).astype('f4'),(160,160),interpolation=cv2.INTER_LINEAR) for k in (d['S'][s],v,q)])
idx=L['i'][P::N] if mode=='real' else L['sim_i'][P::N]; rng=np.random.default_rng(1000+P); F,E,buf,ids=[],[],[],[]; t=time.time()
def flush():
    global buf
    if buf: E.append(NET.run(None,{'x':((np.stack(buf)-MM)/DD).astype('f4')})[0].astype('f2')); buf=[]
for n,i in enumerate(idx):
    a=np.asarray(R[i]); b=np.asarray(V[i]); nr,nv=nois(a),nois(b); ex={}
    if not (nr>0 and nv>0): continue
    if mode=='sim':
        g=np.where(np.isfinite(a),a,0).astype('f4'); cx,cy=int(round(L['c0'][i][0])),int(round(L['c0'][i][1])); q=cv2.GaussianBlur(g,(0,0),1.5)[cy-9:cy+9,cx-9:cx+9]; j=np.unravel_index(np.argmax(q),q.shape); x0,y0=lx.cen(g,cx-9+j[1],cy-9+j[0]); p=ls.draw(rng,max(L['th'][i],.4)); aV,aR,mu=ls.arcs(p,FWV,FWR,rng,x0,y0); a=a+aR; b=b+aV; ex=dict(p,mu=mu,arcmag=float(23.9-2.5*np.log10(max((aV.sum()*23.5045*lx.PX**2),1e-9))),arcpk=float(aV.max()/nv))
    d=lx.split(a,b,nr,nv,off=tuple(L['off'][i]),c0=tuple(L['c0'][i]))
    if d is None: continue
    f=lx.feats(d); f.update(i=int(i),nR=nr,nV=nv,s0=d['s0'],shift=float(np.hypot(*d['shift'])),x0=d['x0'],y0=d['y0'],**{'sim_'+k:v for k,v in ex.items()}); F.append(f)
    if EMB: buf.append(stamp(d))
    if len(buf)==32: flush()
    if n%1000==999: print(n+1,'of',len(idx),round(time.time()-t),'s',flush=True)
flush(); pickle.dump((pd.DataFrame(F).to_dict('list'),np.concatenate(E) if E else None),open(OUT,'wb'),protocol=5); print('DONE',len(F),round(time.time()-t),'s',flush=True)
