import sys,os,csv,pickle,time,concurrent.futures as cf; G=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,G+'/../lib')
import asassn,numpy as np
L=list(csv.DictReader(open(sys.argv[1]))); out=sys.argv[2]; X=pickle.load(open(out,'rb')) if os.path.exists(out) else {}
def f(r):
    i=int(r['source_id'])
    if i in X: return i,X[i]
    try:
        u=asassn.find(r['ra'],r['dec'],0.05); 
        if not u: return i,[]
        o=[]
        for q in u[:2]:
            t=asassn.lc(q)
            if not t: continue
            a=[]
            for w in csv.DictReader(t.splitlines()):
                try: a.append((float(w['hjd']),float(w['mag']),float(w['mag_err']),w['camera']))
                except Exception: pass
            o.append(a)
        return i,o
    except Exception as e: return i,'ERR '+repr(e)[:120]
t=time.time()
with cf.ThreadPoolExecutor(5) as ex:
    for k,(i,o) in enumerate(ex.map(f,L)):
        if not isinstance(o,str): X[i]=o
        if k%50==49: print(k+1,len(X),sum(1 for v in X.values() if v and len(v[0])>50),round(time.time()-t),'s',flush=True); pickle.dump(X,open(out,'wb'))
pickle.dump(X,open(out,'wb')); print('DONE',len(X),sum(1 for v in X.values() if v and len(v[0])>50),round(time.time()-t),'s',flush=True)
