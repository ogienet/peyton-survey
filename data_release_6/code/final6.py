"""The table of the 40 finds: my measurements after the second check, the second check itself, other telescopes, groups. Writes .cache/r6/final6.json"""
import os,sys,json,csv,re; sys.path[:0]=[os.getcwd(),'peyton6']
import numpy as np, list6; from astropy.cosmology import FlatLambdaCDM; from astropy.coordinates import SkyCoord, get_constellation; C=FlatLambdaCDM(70,.3)
A={a['n']:a for a in json.load(open('.cache/r5/master0.json'))}; R={n:m for n,_,m in json.load(open('.cache/r6/remeas.json'))}; T={t['n']:t for t in json.load(open('.cache/r5/tasks_wide.json'))}
O={}
for o in json.load(open('.cache/r6/other_nocore2.json')):
    if 'error' in o or o.get('sigma') is None: continue
    O.setdefault(int(o['no']),[]).append(o)
K=json.load(open('.cache/r6/check6_key.json')); SW={K[r['place']]:r for r in csv.DictReader(open('.cache/check6/wide/result.csv'))}; SS={K[r['place']]:r for r in csv.DictReader(open('.cache/check6/shape/result.csv'))}
G=json.load(open('.cache/r6/groups.json')); NEAR={int(k):v.get('near') for k,v in G.items()}; NEAR[269]=10; NEAR[288]=10
FIX={548:dict(S=516.0,S14=88.8,e14=3.5,alpha=-.77),257:dict(S=1438.4,S14=229.9,e14=3.6,alpha=-.81),173:dict(S14=13.2,e14=4.6,alpha=-1.79,ealpha=.08)}      # 173: the fit of steep_clouds.csv, because a bright source lies on it
HOME={269:(135.0757,7.75987),173:(110.21034,21.29024),288:(264.587219,37.559399)}
B=json.load(open('.cache/r5/blind_result.json')) if os.path.exists('.cache/r5/blind_result.json') else []; SC={x['id']:x['score'] for x in B if x.get('what')=='find'}
F=[]
for x in list6.L:
    n=x['n']; a=dict(A[n]); a.update(FIX.get(n,{})); f=dict(no=x['no'],n=n,kind=x['kind'],obj=x['obj'],title=x['title'],cap=x['cap'],what=x['what'],listed=x['listed'],note=x['note'],first=x.get('first',''),link=x.get('link',''),z=x['z'],zs=x['zs'])
    h=HOME.get(n) or (a['host'][:2] if a['host'] and n!=111 else None); f['home']=h; w=a['kind']=='wide'
    if w:
        m=R[n]; t=T[n]; c=np.cos(np.radians(t['dec'])); f.update(S=m['S144'],size=m['las'],area=m['area'],mid=[round(t['ra']+m['cx']/60/c,4),round(t['dec']+m['cy']/60,4)]); g=next(iter(O.get(n,[])),None); f['glow']=round(float(g['flux144']),1) if g and g.get('flux144') else m['S144']
        f['tel']=[dict(s=o['survey'],sig=o['sigma'],S=round(o['flux_mJy'],1),e=round(o['err'],1),al=o['index'] if o['index']==o['index'] else None,ea=o['index_err'],high=o['as_high'],copies=o['copies']) for o in O.get(n,[])]; r=SW[n]
    else:
        f.update(S=a['S'],size=a['las'],area=a['area'],mid=[a['ra'],a['dec']],S14=a['S14'],e14=a['e14'],alpha=a['alpha'],lim=a['lim'],glow=None,tel=[]); r=SS[n]
        ea=abs(a['e14']/a['S14'])/np.log(1400/144); f['ealpha']=a.get('ealpha') or round(float(np.hypot(ea,.1/np.log(1400/144))),2)
    f['second']=dict(S=float(r['flux144_mJy']),lo=float(r['flux144_low']),hi=float(r['flux144_high']),size=float(r['size_arcmin']),nvss=float(r['nvss_mJy']),env=float(r['nvss_err']),al=r['alpha_144_1400'],home=r['home_name'],conf=r['home_confidence'])
    if n==288: f['lobe']=f['size']; f['size']=20.0; f['mid']=[264.6205,37.3697]
    f['mpc']=round(float(f['size']*C.kpc_proper_per_arcmin(x['z']).value/1000),3) if x['z'] else None
    f['near']=NEAR.get(n); f['score']=SC.get(n); q=h or f['mid']; k=SkyCoord(q[0],q[1],unit='deg'); f['const']=get_constellation(k); f['b']=round(float(k.galactic.b.deg),1); f['pos']=[round(q[0],4),round(q[1],4)]
    best=[o for o in f['tel'] if o['sig']>=3]; f['ev']='strong' if (best or not w) else 'fair'; f['hint']=[o for o in f['tel'] if 2<=o['sig']<3]
    F.append(f)
json.dump(F,open('.cache/r6/final6.json','w'),indent=0)
if __name__=='__main__':
    for f in F: print(f['no'][7:],f['n'],f['obj'][:28],'z',f['z'],'S',f['S'],'glow',f['glow'],'size',f['size'],'Mpc',f['mpc'],'|2nd',f['second']['S'],f['second']['size'],'|',' '.join(f"{o['s']} {o['sig']}" for o in f['tel']) or f"{f['S14']}+-{f['e14']} {f['alpha']}+-{f['ealpha']}",f['ev'],'near',f['near'],'score',f['score'])
    r=np.array([f['second']['S']/f['S'] for f in F if f['n']!=288]); q=np.array([f['second']['size']/f['size'] for f in F if f['n']!=288]); print('second/first light: median',np.median(r),'range',r.min(),r.max(),'16-84',np.percentile(r,[16,84]),'size',np.median(q),q.min(),q.max())
    print('giants >= .7',[(f['no'][7:],f['mpc']) for f in F if f['mpc'] and f['mpc']>=.7]); print('scores',sorted(f['score'] for f in F if f['score'])[:5],sum(f['score'] is None for f in F)); print('strong',sum(f['ev']=='strong' for f in F))
