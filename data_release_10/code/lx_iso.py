"""Peyton Survey X: takes a smooth model of the galaxy (rings of light, terms m=0 to 4, fitted robustly) off both pictures and measures arcs in what is left.
usage: lx_iso.py real SET PART PARTS OUT.pkl | lx_iso.py sim - PART PARTS OUT.pkl   (SET: 1 or 2)"""
import os,sys,time,pickle,ctypes,numpy as np,pandas as pd,cv2,onnxruntime as ort
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),''); sys.path.insert(0,D); import lxlib as lx,lxsim as ls
IS=ctypes.CDLL(D+'iso2.so'); FP=ctypes.POINTER(ctypes.c_float); UP=ctypes.POINTER(ctypes.c_ubyte); lx.setblur(.55,0.)
def iso(a,bad,x0,y0,q,pa,nz,sysf=.012,nit=7,clip=2.6):
    a=np.ascontiguousarray(a,'f4'); b=np.ascontiguousarray(bad,'u1'); m=np.zeros_like(a); k=np.zeros(a.shape,'u1')
    e=IS.iso(a.ctypes.data_as(FP),b.ctypes.data_as(UP),a.shape[0],ctypes.c_double(x0),ctypes.c_double(y0),ctypes.c_double(q),ctypes.c_double(pa),ctypes.c_double(nz),ctypes.c_double(sysf),m.ctypes.data_as(FP),k.ctypes.data_as(UP),nit,ctypes.c_double(clip)); return m if e==0 else None
def nois(a):
    e=np.concatenate([a[:16].ravel(),a[-16:].ravel(),a[16:-16,:16].ravel(),a[16:-16,-16:].ravel()]).astype('f4'); e=e[np.isfinite(e)&(e!=0)]
    if len(e)<200: return np.nan
    m=np.median(e); return float(1.4826*np.median(m-e[e<m]))
def n1(e): return 1.4826*np.median(np.abs(e[e<np.median(e)]-np.median(e)))
def maps(d):
    """signal-to-noise pictures of what is left: Euclid, Roman, both together"""
    o=(d['r']>45)&~d['bad']; out={}
    if o.sum()<300: return None
    for k in 'VR':
        m=iso(d[k],d['bad'],d['x0'],d['y0'],d['q'],d['pa'],max(float(n1(d[k][o])),1e-6))
        if m is None: return None
        i=np.where(d['bad'],0,d[k]-m); q=cv2.GaussianBlur(i,(0,0),1.); s=n1(q[o]); g=np.sqrt(s*s+(.022*cv2.GaussianBlur(np.clip(m,0,None),(0,0),1.))**2); out[k]=np.clip(np.where(d['bad'],0,q/g),-8,25).astype('f4')
        d['i'+k]=i
    out['B']=((out['V']+out['R'])/np.sqrt(2)).astype('f4'); return out
def sc(a,lo=-3.,hi=15.): z=np.clip((a-lo)/(hi-lo),0,1)*5; return np.arcsinh(z)/np.arcsinh(5.)
def stamp(d,M,w=42):
    x0,y0=int(round(d['x0'])),int(round(d['y0'])); s=(slice(max(0,y0-w),y0+w),slice(max(0,x0-w),x0+w)); return np.stack([cv2.resize(sc(k[s]).astype('f4'),(160,160),interpolation=cv2.INTER_LINEAR) for k in (np.clip(d['S'],-8,25),M['V'],M['R'])])
def feats(d,M):
    f={}; r=d['r']
    for k in 'VRB': lx.pol(np.where(r<4.5,np.clip(M[k],-8,3),M[k]).astype('f4'),d,f,'i'+k+'_')
    for a,b,z in ((5,14,'0'),(14,32,'1'),(32,66,'2')):
        m=(r>a)&(r<b)&~d['bad']; v,u=M['V'][m],M['R'][m]; f['iVpos'+z]=float((v>2.5).mean()); f['iVneg'+z]=float((v<-2.5).mean()); f['iRpos'+z]=float((u>2.5).mean()); f['iRneg'+z]=float((u<-2.5).mean()); f['icor'+z]=float(np.corrcoef(v,u)[0,1]) if len(v)>20 and v.std()>0 and u.std()>0 else 0.
    return f
if __name__=='__main__':
    mode,st,P,N,OUT=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]; st='' if st in('1','-') else st
    R=np.load(D+f'r{st}.npy',mmap_mode='r'); V=np.load(D+f'v{st}.npy',mmap_mode='r'); so=ort.SessionOptions(); so.intra_op_num_threads=1; so.inter_op_num_threads=1; NET=ort.InferenceSession(D+'nano160.onnx',so,providers=['CPUExecutionProvider']); MM=np.array([.485,.456,.406],'f4').reshape(1,3,1,1); DD=np.array([.229,.224,.225],'f4').reshape(1,3,1,1)
    if mode=='sim': S1=pickle.load(open(D+'lx_F.pkl','rb'))[2]; PK=['te','q','pa','g','gp','bx','by','mag','re','sq','spa','n','clumps','color']; idx=np.arange(len(S1))[P::N]
    else: idx=np.array(pickle.load(open(D+f'run{st}.pkl','rb'))['i'])[P::N]
    F,E,buf=[],[],[]; t=time.time()
    def flush():
        global buf
        if buf: E.append(NET.run(None,{'x':((np.stack(buf)-MM)/DD).astype('f4')})[0].astype('f2')); buf=[]
    for n,k in enumerate(idx):
        if mode=='sim':
            r=S1.loc[k]; p={c:float(r['sim_'+c]) for c in PK}; p['clumps']=int(p['clumps']); i=int(r.i); a,b=np.asarray(R[i]),np.asarray(V[i]); aV,aR,mu=ls.arcs(p,.203,.189,np.random.default_rng(9000+k),float(r.x0),float(r.y0)); a=(a+aR).astype('f4'); b=(b+aV).astype('f4')
        else: a,b=np.asarray(R[k]),np.asarray(V[k])
        nr,nv=nois(a),nois(b)
        if not (nr>0 and nv>0): continue
        d=lx.split(a,b,nr,nv)
        if d is None: continue
        M=maps(d)
        if M is None: continue
        f=feats(d,M); f['i' if mode!='sim' else 'k']=int(k); F.append(f); buf.append(stamp(d,M))
        if len(buf)==32: flush()
        if n%500==499: print(n+1,'of',len(idx),round(time.time()-t),'s',flush=True)
    flush(); pickle.dump((pd.DataFrame(F).to_dict('list'),np.concatenate(E)),open(OUT,'wb'),protocol=5); print('DONE',len(F),round(time.time()-t),'s',flush=True)
