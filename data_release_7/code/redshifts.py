"""Peyton Survey VII: redshift estimates (Legacy Surveys DR9) and redshifts from spectra (SDSS, DESI DR1) around the galaxies, from the Legacy Surveys sky viewer"""
import sys,os,json,pickle,time,math,urllib.request,numpy as np,concurrent.futures as cf
D=sys.argv[1]; L=pickle.load(open(D+'/ned7_in.pkl','rb')); P=np.array([(a,b) for _,a,b,_ in L]); f=D+'/ls7.pkl'; O=pickle.load(open(f,'rb')) if os.path.exists(f) else {}
def get(nm,a0,a1,b0,b1):
    u=f'https://www.legacysurvey.org/viewer/{nm}/1/cat.json?ralo={a0:.5f}&rahi={a1:.5f}&declo={b0:.5f}&dechi={b1:.5f}'
    for k in range(4):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Peyton-Survey/1.0 (ogiebo@gmail.com)'}),timeout=60).read())
        except Exception as e: err=repr(e)[:100]; time.sleep(3+4*k)
    return {'err':err}
def tiles(s):
    """boxes of s degrees that hold a galaxy, with a small margin"""
    T={}
    for a,b in P:
        j=math.floor(b/s); c=math.cos(math.radians((j+.5)*s)); i=math.floor(a*c/s); T.setdefault((i,j),c)
    m=6/3600
    return {(s,i,j):((i*s-m)/c,((i+1)*s+m)/c,j*s-m,(j+1)*s+m) for (i,j),c in T.items()}
J=[(nm,k,v) for nm,s in (('desi-spec-dr1',.25),('spec',.25),('photoz-dr9',.07)) for k,v in tiles(s).items() if (nm,k) not in O]; print('boxes',len(J),flush=True); t=time.time()
with cf.ThreadPoolExecutor(3) as ex:
    fu={ex.submit(get,nm,*v):(nm,k) for nm,k,v in J}
    for n,x in enumerate(cf.as_completed(fu)):
        O[fu[x]]=x.result()
        if n%100==0: pickle.dump(O,open(f+'.t','wb')); os.replace(f+'.t',f); print(n,round(time.time()-t),'s errors',sum('err' in v for v in O.values()),flush=True)
pickle.dump(O,open(f,'wb')); print('DONE',len(O),round(time.time()-t),'s errors',sum('err' in v for v in O.values()),flush=True)
