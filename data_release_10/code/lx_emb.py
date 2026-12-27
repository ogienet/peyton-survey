"""Peyton Survey X: picture features (a galaxy network, Zoobot) of chosen galaxies and of the made-up lenses. usage: lx_emb.py JOB.pkl PART PARTS OUT.npz   JOB: list of (set, i, row of the made-up lens or None)"""
import os,sys,time,pickle,numpy as np
sys.argv_=sys.argv; J=pickle.load(open(sys.argv[1],'rb')); P,N,OUT=int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),''); sys.path.insert(0,D); import cv2,lxlib as lx,lxsim as ls,onnxruntime as ort
lx.setblur(.55,0.); so=ort.SessionOptions(); so.intra_op_num_threads=1; so.inter_op_num_threads=1; NET=ort.InferenceSession(D+'nano160.onnx',so,providers=['CPUExecutionProvider']); MM=np.array([.485,.456,.406],'f4').reshape(1,3,1,1); DD=np.array([.229,.224,.225],'f4').reshape(1,3,1,1)
R={s:np.load(D+f'r{s}.npy',mmap_mode='r') for s in ('','2')}; V={s:np.load(D+f'v{s}.npy',mmap_mode='r') for s in ('','2')}
def nois(a):
    e=np.concatenate([a[:16].ravel(),a[-16:].ravel(),a[16:-16,:16].ravel(),a[16:-16,-16:].ravel()]).astype('f4'); e=e[np.isfinite(e)&(e!=0)]; m=np.median(e); return float(1.4826*np.median(m-e[e<m]))
def sc(a,lo=-3.,hi=15.): z=np.clip((a-lo)/(hi-lo),0,1)*5; return np.arcsinh(z)/np.arcsinh(5.)
def stamp(d,w=48):
    x0,y0=int(round(d['x0'])),int(round(d['y0'])); s=(slice(max(0,y0-w),y0+w),slice(max(0,x0-w),x0+w)); g=d['sg'][s]; ok=(d['r'][s]<66)&~d['bad'][s]; q=cv2.GaussianBlur(d['Rres'],(0,0),.8)[s]*max(d['a0'],.03)/g; v=cv2.GaussianBlur(np.nan_to_num(d['Vres']),(0,0),.8)[s]/g
    return np.stack([cv2.resize((sc(k)*ok).astype('f4'),(160,160),interpolation=cv2.INTER_LINEAR) for k in (d['S'][s],v,q)])
def arcs_again(p,x0,y0):
    rng=np.random.default_rng(p['seed']); return ls.arcs(p,.203,.189,rng,x0,y0)
OF={s:(lambda q:(q['off'],q['c0']))(pickle.load(open(D+f'run{s}.pkl','rb'))) for s in ('','2')}; t=time.time(); B=J[P::N]; K,E,buf=[],[],[]
def flush():
    global buf
    if buf: E.append(NET.run(None,{'x':((np.stack(buf)-MM)/DD).astype('f4')})[0].astype('f2')); buf=[]
for n,(k,s,i,p) in enumerate(B):
    a=np.asarray(R[s][i]); b=np.asarray(V[s][i]); nr,nv=nois(a),nois(b)
    if p is not None:
        g=np.where(np.isfinite(a),a,0).astype('f4'); q=cv2.GaussianBlur(g,(0,0),1.5)[63:81,63:81]; j=np.unravel_index(np.argmax(q),q.shape); x0,y0=lx.cen(g,63+j[1],63+j[0]); aV,aR,_=arcs_again(p,x0,y0); a=a+aR; b=b+aV
    d=lx.split(a,b,nr,nv,off=tuple(OF[s][0][i]),c0=tuple(OF[s][1][i]))
    if d is None: continue
    K.append(k); buf.append(stamp(d))
    if len(buf)==32: flush()
    if n%500==499: print(n+1,'of',len(B),round(time.time()-t),'s',flush=True)
flush(); np.savez(OUT,k=np.array(K),e=np.concatenate(E)); print('DONE',len(K),round(time.time()-t),'s',flush=True)
