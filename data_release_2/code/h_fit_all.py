# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
import sys,os,pickle,time,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); D=os.environ.get('PEYTON_WORK','working_data')+'/euclid'; import numpy as np,cv2,ringfit2 as R; cv2.setNumThreads(1)
a,n=[int(v) for v in sys.argv[1].split('/')]; Q=pickle.load(open(D+'/ring_vis2.pkl','rb')); K=sorted(Q)[a::n]; O={}; t=time.time()
for k,i in enumerate(K):
    d=Q[i]; c=d['c']; p=d['p']; a0=p[2]*d['rk']; has=np.isfinite(c['x']) and c['r90']>=2; o={}
    for nm,core in (('round',(c['x'],c['y']) if has else None),('ell',(c['x'],c['y'],max(p[3],.35),p[4]) if has else None)):
        if nm=='ell' and not has: continue
        g,ns=R.prep(d['v'],core); F=R.fit(g,ns,p[0],p[1],a0); o[nm]=[(s,q,R.measure(g,ns,q)) for s,q in F[:4]]; m0=R.measure(g,ns,p); o[nm+'_old']=(float(R.score(np.arcsinh(g/(4*ns)).astype('f8'),np.array([p]),R.CT,R.ST)[0]),p,m0)
    O[i]=o
    if k%40==39: print(a,k+1,len(K),round(time.time()-t),flush=True); pickle.dump(O,open(f'{D}/fit2_{a}.pkl','wb'))
pickle.dump(O,open(f'{D}/fit2_{a}.pkl','wb')); print('DONE',a,len(O),round(time.time()-t),flush=True)
