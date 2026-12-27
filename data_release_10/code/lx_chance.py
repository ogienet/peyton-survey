"""Peyton Survey X: how often does a long, narrow neighbor lie beside a heavy galaxy by chance, and how is it turned? Lists all separate streaks of light 0.5 to 1.8 arcseconds from the ranked galaxies.
usage: lx_chance.py SET PART PARTS OUT.pkl"""
import os,sys,time,pickle,ctypes,numpy as np,cv2
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),''); sys.path.insert(0,D); import lxlib as lx,lx_iso as li
li.IS=ctypes.CDLL(D+'iso3.so'); st,P,N,OUT=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; st='' if st=='1' else st
R=np.load(D+f'r{st}.npy',mmap_mode='r'); V=np.load(D+f'v{st}.npy',mmap_mode='r'); K=pickle.load(open(D+'rank_new.pkl','rb'))['A1' if st=='' else 'A2']; K=K[~K.extra.astype(bool)]; idx=K.i.values.astype(int)[P::N]; O=[]; t=time.time(); nd=0
for n,i in enumerate(idx):
    a,b=np.asarray(R[i]),np.asarray(V[i]); nr,nv=li.nois(a),li.nois(b)
    if not (nr>0 and nv>0): continue
    d=lx.split(a,b,nr,nv)
    if d is None: continue
    M=li.maps(d)
    if M is None: continue
    nd+=1; X=lx.xx-d['x0']; Y=lx.yy-d['y0']; rr=np.hypot(X,Y)
    for k in 'VR':
        S=M[k]; m=((S>2.5)&(rr>5.)&(rr<40)&~d['bad']).astype('u1'); c,lab,s,ce=cv2.connectedComponentsWithStats(m,connectivity=8)
        for j in range(1,c):
            if s[j,4]<18: continue
            g=lab==j; r0=rr[g]
            if r0.min()<7.5 or r0.max()>38: continue            # separate from the core, and whole
            w=np.clip(S[g],0,12.); W=w.sum(); x,y=(w*X[g]).sum()/W,(w*Y[g]).sum()/W; dd=np.hypot(x,y)
            if not 9<dd<33: continue
            u,v=X[g]-x,Y[g]-y; p,q,r=(w*u*u).sum()/W,(w*v*v).sum()/W,(w*u*v).sum()/W; th=.5*np.arctan2(2*r,p-q); e=np.sqrt(((p-q)/2)**2+r*r); l1,l2=np.sqrt((p+q)/2+e),np.sqrt(max((p+q)/2-e,.05)); tan=np.arctan2(y,x)+np.pi/2; ti=np.degrees((th-tan+np.pi/2)%np.pi-np.pi/2); O.append((i,k,float(x),float(y),float(dd*lx.PX),float(ti),float(l1),float(l2),float(S[g].sum()/np.sqrt(s[j,4])),int(s[j,4])))
    if n%1000==999: print(n+1,len(idx),len(O),round(time.time()-t),'s',flush=True)
pickle.dump((nd,O),open(OUT,'wb')); print('DONE',nd,len(O),round(time.time()-t),'s',flush=True)
