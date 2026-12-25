# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""Peyton Survey II, Euclid: index of picture tiles: file names and sky positions"""
import sys,os,re,json,time,concurrent.futures as cf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); D=os.environ.get('PEYTON_WORK','working_data')+'/euclid'; os.makedirs(D,exist_ok=True); from pslib import *
EB='nasa-irsa-euclid-dr1'; P,_,_=s3list(EB,'dr1/MER/','/'); print(len(P),flush=True); O=D+'/tiles.json'; T=json.load(open(O)) if os.path.exists(O) else {}
def one(p):
    k=p.rstrip('/').split('/')[-1]
    if k in T: return k,T[k]
    try:
        d={}
        for sub in ('VIS/','NISP/'):
            _,K,_=s3list(EB,p+sub)
            for a,s in K:
                m=re.search(r'BGSUB-MOSAIC-(VIS|NIR-[YJH])_TILE',a)
                if m: d[m[1]]=a
        if 'VIS' not in d: return k,None
        h=s3get(EB,d['VIS'],(0,14399)).decode('latin1'); g=lambda n:(lambda m:float(m[1]) if m else None)(re.search(r'\b'+n+r'\s*=\s*([-+.\dEe]+)',h))
        n=(h.find('END'+' '*77)//2880+1)*2880; d['w']=[g(x) for x in ('CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD1_2','CD2_1','CD2_2','CDELT1','CDELT2','NAXIS1','NAXIS2','BITPIX')]; d['off']=n; return k,d
    except Exception as e: return k,repr(e)[:80]
t=time.time()
with cf.ThreadPoolExecutor(24) as ex:
    for j,(k,d) in enumerate(ex.map(one,P)):
        if isinstance(d,dict): T[k]=d
        elif d: print(k,d,flush=True)
        if j%1000==999: print(j+1,len(T),round(time.time()-t),'s',flush=True); json.dump(T,open(O,'w'))
json.dump(T,open(O,'w')); print('DONE',len(T),round(time.time()-t),'s',flush=True)
