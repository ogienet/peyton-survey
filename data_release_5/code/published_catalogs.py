"""Peyton Survey V: copies published catalogs of rings, mergers, peculiar galaxies, lenses and active galaxies from the mirror of VizieR at Harvard. usage: published_catalogs.py folder"""
import urllib.request,urllib.parse,pickle,time,sys
import pandas as pd
EU=sys.argv[1]
SRC=['VII/155','VII/34C','VII/26D','VII/190','J/MNRAS/518/5692','J/ApJS/231/2','J/A+A/653/A71','J/ApJ/651/676','J/A+A/661/A52',
 'J/ApJS/279/52','J/ApJS/181/572','J/MNRAS/491/3767','J/ApJS/96/39','J/A+AS/129/357','J/A+AS/104/1','J/MNRAS/471/4027','J/MNRAS/418/244','J/A+A/554/A11','J/A+A/386/140',
 'J/ApJ/948/40','J/A+A/704/A234','J/ApJS/181/233','J/MNRAS/514/3294','J/ApJS/237/36','VII/170','VII/192','VII/74A','VII/236','VII/77','J/MNRAS/443/3528','J/AJ/139/1212','J/A+A/422/941','J/ApJ/857/144','J/ApJ/765/28','J/A+A/701/A182','J/ApJS/262/39','J/ApJS/280/69','J/PASP/125/2','J/AJ/134/2385','J/AJ/168/90','J/ApJ/663/734','J/AJ/130/2647','J/ApJ/925/70','J/A+A/714/A74',
 'J/ApJS/243/17','J/MNRAS/484/5330','J/ApJS/232/15','J/ApJS/259/27','J/ApJ/909/27','J/ApJ/894/78','J/A+A/644/A163','J/A+A/688/A34','J/MNRAS/484/3879','J/ApJ/954/68','J/A+A/712/A207','J/A+A/710/A366','J/A+A/666/A1','J/other/RAA/22.F5014','J/A+A/693/A291','J/ApJ/928/87','J/A+A/668/A73']
def vparse(t):
    out=[];name=title=None;blk=[]
    def flush():
        L=[l for l in blk if l.strip()]
        if len(L)>=4 and name:
            hd_=L[0].split('\t'); rows=[l.split('\t') for l in L[3:]]; rows=[r+['']*(len(hd_)-len(r)) for r in rows]; out.append((name,title,pd.DataFrame([r[:len(hd_)] for r in rows],columns=[h.strip() for h in hd_]).map(str.strip)))
    for l in t.splitlines():
        if l.startswith('#'):
            if l.startswith('#Table') or l.startswith('#RESOURCE'): flush(); blk=[]
            if l.startswith('#Table'): name=l.split('\t')[1].strip(' :') if '\t' in l else l
            if l.startswith('#Title'): title=l[7:].strip()
            continue
        blk.append(l)
    flush(); return out
V={}
for s in SRC:
    for k in range(2):
        try:
            u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode([('-source',s),('-out.max','400000'),('-oc.form','dec'),('-out.add','_RAJ2000,_DEJ2000')]); t=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Peyton-Survey/1.0 (CONTACT_EMAIL)'}),timeout=240).read().decode('utf-8','replace'); T=[]
            for nm,ti,d in vparse(t):
                if '_RAJ2000' not in d.columns: continue
                a=pd.to_numeric(d['_RAJ2000'],errors='coerce'); b=pd.to_numeric(d['_DEJ2000'],errors='coerce'); ok=a.notna()&b.notna(); d=d[ok].reset_index(drop=True); d.insert(0,'ra_',a[ok].values); d.insert(1,'de_',b[ok].values)
                if len(d): T.append((nm,ti,d))
            V[s]=T; print(s,[len(x[2]) for x in T],flush=True); break
        except Exception as e: print(s,repr(e)[:100],flush=True); time.sleep(3)
    pickle.dump(V,open(EU+'/vz5.pkl','wb')); time.sleep(.6)
print('done',flush=True)
