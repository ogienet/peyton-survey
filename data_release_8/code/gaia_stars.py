"""Peyton Survey: the stars of ESA's Gaia catalog (early DR3) around a list of positions, from the Legacy Surveys sky viewer.
usage: gaia8.py POS.npy OUT.pkl [STEP degrees]   (POS: array of ra, dec)"""
import sys,os,json,pickle,time,math,urllib.request,numpy as np,pandas as pd,concurrent.futures as cf
P=np.load(sys.argv[1]); f=sys.argv[2]; s=float(sys.argv[3]) if len(sys.argv)>3 else .25; O=pickle.load(open(f+'.boxes','rb')) if os.path.exists(f+'.boxes') else {}
def get(v):
    u='https://www.legacysurvey.org/viewer/gaia-edr3/1/cat.json?ralo=%.5f&rahi=%.5f&declo=%.5f&dechi=%.5f'%v
    for k in range(4):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Peyton-Survey/1.0 (ogiebo@gmail.com)'}),timeout=90).read())
        except Exception as e: err=repr(e)[:100]; time.sleep(3+4*k)
    return {'err':err}
T={}
for a,b in P:
    j=math.floor(b/s); c=math.cos(math.radians((j+.5)*s)); i=math.floor(a*c/s); T.setdefault((i,j),c)
m=60/3600; B={(i,j):((i*s-m)/c,((i+1)*s+m)/c,j*s-m,(j+1)*s+m) for (i,j),c in T.items()}; J=[k for k in B if k not in O or 'err' in O[k]]; print('boxes',len(B),'to do',len(J),flush=True); t=time.time()
with cf.ThreadPoolExecutor(3) as ex:
    fu={ex.submit(get,B[k]):k for k in J}
    for n,x in enumerate(cf.as_completed(fu)):
        O[fu[x]]=x.result()
        if n%20==0: print(n,round(time.time()-t),'s errors',sum('err' in v for v in O.values()),flush=True); pickle.dump(O,open(f+'.boxes','wb'))
pickle.dump(O,open(f+'.boxes','wb')); R=[]
for o in O.values():
    if 'rd' not in o: continue
    q=pd.DataFrame({k:v for k,v in o.items() if isinstance(v,list) and len(v)==len(o['rd']) and k!='rd'}); q['ra']=[x[0] for x in o['rd']]; q['dec']=[x[1] for x in o['rd']]; R.append(q)
G=pd.concat(R,ignore_index=True).drop_duplicates('sourceid') if R else pd.DataFrame(); G.to_pickle(f); print('DONE',len(G),'stars; boxes with an error',sum('err' in v for v in O.values()),round(time.time()-t),'s',flush=True)
