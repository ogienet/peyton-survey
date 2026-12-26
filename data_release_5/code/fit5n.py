# Peyton Survey Data Release 5. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""Peyton Survey V: move the network's ellipse of every candidate onto the crest of its ring and measure it. usage: fit5n.py part of"""
import sys; from v5lib import *; import g_measure as GM, ringfit, ringfit2; cv2.setNumThreads(1)
from collections import OrderedDict
class Disk(dict):
    """pictures read from disk when asked for, the last few kept"""
    def __init__(s,d,n=12): super().__init__(); s.d=d; s.n=n; s.o=OrderedDict()
    def __getitem__(s,j):
        if j in s.o: s.o.move_to_end(j); return s.o[j]
        v=pickle.load(open(f'{s.d}/{int(j)}.pkl','rb')); s.o[j]=v
        if len(s.o)>s.n: s.o.popitem(last=False)
        return v
    def __setitem__(s,j,v): s.o[j]=v
    def __contains__(s,j): return os.path.exists(f'{s.d}/{int(j)}.pkl')
    def get(s,j,q=None): return s[j] if j in s else q
GM.SA=Disk(EU+'/sv5'); GM.SB={}; GM.RG={}; GM.RGn={}; GM.RGo={}; GM.C2={}; GM.C2n={}; GM.KDm={}; GM.kindn={}; GM.tag={}; GM.n2t={390:'none'}; GM.CO={}; GM.EV={}
class Col:
    def __init__(s,k): s.k=k
    def __getitem__(s,j): return rec(int(j))[s.k]
GM.ei={'ra':Col('ra'),'dec':Col('dec'),'id':Col('object_id')}
def setp(j,p):
    p=[float(v) for v in p]; r=dict(p=p,m=dict(ridge=1.)); GM.RG[j]=r; GM.RGn[j]=r; GM.RGo[j]=r; c=GM.core2(j,p); GM.C2[j]=c; GM.C2n[j]=c; GM.tag[j]='v'; GM.KDm[j]='core' if c['r90']>=2 else 'no clear core'; return c
def emask(p,n): m=np.zeros((n,n),np.uint8); cv2.ellipse(m,((float(p[0]),float(p[1])),(2*float(p[2]),2*float(p[2]*p[3])),float(np.degrees(p[4]))),1,-1); return m>0
def iou(p,q,n): a,b=emask(p,n),emask(q,n); return float((a&b).sum()/max((a|b).sum(),1))
if __name__=='__main__':
    a,n=int(sys.argv[1]),int(sys.argv[2]); EN5=pickle.load(open(EU+'/en5.pkl','rb')); O={}; t=time.time(); L=[int(j) for j in cand.j][a::n]
    for k,j in enumerate(L):
        p0=list(EN5[j]); c0=setp(j,p0); o=dict(p0=p0,core0=c0,cov0=GM.cov2(j,p0)); N=2*GM.SA[j]['h']
        try: r=GM.refit2(j,p0)
        except Exception as e: r=None; o['err']=repr(e)[:80]
        if r is not None:
            p=r['p']; o.update(p=p,n=r['n'],used=r['used'],iou=iou(p0,p,N),cov=GM.cov2(j,p)); c=setp(j,p); o['core']=c
            try: o['closure']=GM.closure(j); o['even']=GM.even(j)
            except Exception as e: o['err2']=repr(e)[:80]
        O[j]=o
        if k%50==49: print(a,k+1,round(time.time()-t),flush=True)
    pickle.dump(O,open(f'{EU}/fin5_{a}.pkl','wb')); print('DONE',a,len(O),round(time.time()-t),flush=True)
