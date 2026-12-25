"""outside checks for a list of stars: VSX name, ZTF light curves, NEOWISE infrared history. usage ext.py list.csv out.pkl"""
import sys,os,csv,io,json,time,pickle,concurrent.futures as cf,urllib.parse; G=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,G+'/../lib')
from pslib import *
L=list(csv.DictReader(open(sys.argv[1]))); out=sys.argv[2]; X=pickle.load(open(out,'rb')) if os.path.exists(out) else {}
def vsx(r):
    u='https://www.aavso.org/vsx/index.php?view=api.list&coords='+urllib.parse.quote(f"{r['ra']} {r['dec']}")+'&radius=0.0028&format=json'
    try:
        j=json.loads(get(u,timeout=40,tries=3)).get('VSXObjects'); 
        if not j: return []
        o=j.get('VSXObject',[]); o=o if isinstance(o,list) else [o]; return [{k:x.get(k) for k in('Name','VariabilityType','Period','MaxMag','MinMag','AUID','Discoverer')} for x in o]
    except Exception as e: return 'ERR '+repr(e)[:100]
import ztfs3,threading,numpy as np
SEM=threading.Semaphore(2)
def ztf(r):
    if float(r['dec'])<-28.5: return None
    try:
        with SEM: o=ztfs3.lc(float(r['ra']),float(r['dec']))
        return [] if not o else [(a,b,np.asarray(c,'f8')) for a,b,c in o]
    except Exception as e: return 'ERR '+repr(e)[:100]
def neo(r):
    u=f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=neowiser_p1bs_psd&spatial=cone&radius=2.5&radunits=arcsec&objstr={r['ra']}+{r['dec']}&outfmt=1&selcols=mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,cc_flags"
    try:
        x=get(u,timeout=150,tries=3).decode(); L=[l for l in x.split('\n') if l]; h=[l for l in L if l.startswith('|')]
        if not h: return 'ERR no table' if 'ERROR' in x[:400] else []
        n=[c.strip() for c in h[0].strip('|').split('|')]; out=[]
        f=lambda v: float(v) if v not in('null','') else float('nan')
        e=[i for i,c in enumerate(h[0]) if c=='|']
        for l in L:
            if l[0] in '|\\': continue
            v=[l[e[i]:e[i+1]].strip() for i in range(len(e)-1)]; d=dict(zip(n,v)); out.append((f(d['mjd']),f(d['w1mpro']),f(d['w1sigmpro']),f(d['w2mpro']),f(d['w2sigmpro']),f(d['qual_frame']),d.get('cc_flags','')))
        return out
    except Exception as e: return 'ERR '+repr(e)[:100]
def one(r):
    i=int(r['source_id']); d=X.get(i,{})
    for k,f in (('vsx',vsx),('ztf',ztf),('neo',neo)):
        if k not in d or (isinstance(d[k],str)): d[k]=f(r)
    return i,d
t=time.time(); todo=[r for r in L if int(r['source_id']) not in X or any(isinstance(v,str) for v in X[int(r['source_id'])].values())]; print(len(L),'todo',len(todo),flush=True)
with cf.ThreadPoolExecutor(7) as ex:
    for k,(i,d) in enumerate(ex.map(one,todo)):
        X[i]=d
        if k%25==24: print(k+1,round(time.time()-t),'s',sum(isinstance(v,str) for y in X.values() for v in y.values()),'errors',flush=True); pickle.dump(X,open(out+'.t','wb')); os.replace(out+'.t',out)
pickle.dump(X,open(out+'.t','wb')); os.replace(out+'.t',out); print('DONE',len(X),round(time.time()-t),'s',sum(isinstance(v,str) for y in X.values() for v in y.values()),'errors',flush=True)
