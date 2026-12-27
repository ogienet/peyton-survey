"""Peyton Survey, round eleven: which stars fell on the pixels of the new lights in every visit of the field, before and after (afterglow test).
usage: pers.py LIST.pkl OUT.pkl THREADS   (LIST: id, visit, det, x, y; plus the list of visits in time order in VIS.pkl)"""
import os,sys,io,pickle,time,threading,warnings,numpy as np,concurrent.futures as cf
warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code')); from pslib import s3get
import asdf
LK=threading.Lock()
def one(a):
    k,L=a
    for n in range(4):
        try: w=s3get('stpubdata',k.replace('_cal.asdf','_wcs.asdf')); break
        except Exception as e:
            if n==3: return []
            time.sleep(1+n)
    with LK:
        W=asdf.open(io.BytesIO(w),lazy_load=False,memmap=False)['roman']['wcs_l2']; r,d=W(np.array([t[1] for t in L],float),np.array([t[2] for t in L],float),with_bounding_box=False)
    return [(t[0],t[3],k.split('/')[-1][:-9],float(p),float(q)) for t,p,q in zip(L,np.atleast_1d(r),np.atleast_1d(d))]
if __name__=='__main__':
    J=pickle.load(open(sys.argv[1],'rb')); t=time.time(); R=[]
    with cf.ThreadPoolExecutor(int(sys.argv[3])) as ex:
        for n,r in enumerate(ex.map(one,list(J.items()))):
            R+=r
            if n%100==99: print(n+1,'of',len(J),round(time.time()-t),'s',flush=True)
    pickle.dump(R,open(sys.argv[2],'wb')); print('DONE',len(R),round(time.time()-t),'s',flush=True)
