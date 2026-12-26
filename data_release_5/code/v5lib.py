# Peyton Survey Data Release 5. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""Peyton Survey V: the 1,104 ring candidates of the second search, their pictures and helpers. Loads quickly after a restart."""
import os,sys,json,glob,re,time,pickle,pathlib,threading,types
import numpy as np,pandas as pd,cv2
from PIL import Image,ImageDraw,ImageFont
from concurrent.futures import ThreadPoolExecutor
EU=os.environ.get('PEYTON_WORK','working_data')+'/euclid'; G=os.environ.get('PEYTON_REPO',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'))   # G: a copy of this repository
for p_ in (G+'/data_release_4/code',G+'/data_release_2/code',EU+'/../lib',EU):
    if p_ not in sys.path: sys.path.insert(0,p_)
import d_cut as EC
BD=('VIS','NIR-Y','NIR-J','NIR-H')
def xyz_(ra,de): ra=np.radians(np.asarray(ra,float)); de=np.radians(np.asarray(de,float)); return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
def build():
    """one light record for every candidate, taken from the two lists of cutouts"""
    b5=pickle.load(open(EU+'/blind5.pkl','rb')); RG_={'ring','gap'}
    b5=b5[b5.kind=='new']; c=b5[(b5.a.isin(RG_)|b5.b.isin(RG_))|((b5.a=='loop')&(b5.b=='loop'))].copy(); c['cat']=['A' if (a in RG_ and b in RG_) else 'B' if ((a in RG_ and b=='loop') or (b in RG_ and a=='loop')) else 'D' if (a=='loop' and b=='loop') else 'C' for a,b in zip(c.a,c.b)]
    e1=np.load(EU+'/emb.npz')['i']; e2=np.load(EU+'/emb2.npz')['i']; need=[int(j) for j in c.j]; R={}
    for which,e,off,dr in ((0,e1,0,'cut'),(1,e2,len(e1),'cut2')):
        for p in (0,1):
            L=pickle.load(open(f'{EU}/{dr}/{p}.pkl','rb'))
            for j in need:
                if (j<len(e1))==(which==0):
                    r=e[j-off]
                    if int(r['part'])==p: q=dict(L[int(r['k'])]); q.pop('jpg',None); assert int(q['object_id'])==int(r['id']); R[j]=q
            del L
    pickle.dump((c,R),open(EU+'/cand5.pkl','wb')); return c,R
cand,REC=pickle.load(open(EU+'/cand5.pkl','rb')) if os.path.exists(EU+'/cand5.pkl') else build()
rec=lambda j: REC[int(j)]
cand=cand[cand.kind=='new'].reset_index(drop=True)
nj=dict(zip(cand.n.astype(int),cand.j.astype(int))); jn={v:k for k,v in nj.items()}
