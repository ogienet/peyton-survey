"""A check from outside: the entries of NVSS's own catalog (Condon et al. 1998, VizieR VIII/65) that lie in the areas of oddnvss.py. The catalog holds only what stands out from the noise of the map, so its sum is a lower limit for a shape with dim, wide light.
Written on December 27, 2026 for version 1.6. It writes odd_shapes_nvss_catalog.csv."""
import os,sys,csv,time,warnings,urllib.request,urllib.parse; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, oddmeas, oddlist; from scipy import ndimage as nd
def entries(ra,dec,r):
    q=urllib.parse.urlencode({'-source':'VIII/65/nvss','-c':f'{ra:.5f} {dec:+.5f}','-c.rm':f'{r:.1f}','-out':'_RAJ2000,_DEJ2000,S1.4,e_S1.4','-out.max':'500'})
    for t in range(4):
        try: d=urllib.request.urlopen(f'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?{q}',timeout=60).read().decode(); break
        except Exception: time.sleep(5)
    L=[l.split('\t') for l in d.splitlines() if l and not l.startswith('#')]; return [tuple(map(float,a[:4])) for a in L[3:] if len(a)>=4 and a[2].strip()]
if __name__=='__main__':
    out=[]
    for q in oddlist.ODD:
        ra,dec,R=q['ra'],q['dec'],q['R']; ex=[tuple(e) for e in q['ex']]; o,v,big,x,y,sg=oddmeas.measure(ra,dec,R,ex,None,q['seeds'],full=True); px=abs(np.median(np.diff(y[:,y.shape[1]//2])))*60; left=np.zeros_like(big)
        for e in ex: X,Y=oddmeas.off(ra,dec,e[0],e[1]); left|=np.hypot(x-X,y-Y)<=e[2]
        area=nd.binary_dilation(big,iterations=int(round(30/px)))&~left; S=[]
        for a,d,s,e in entries(ra,dec,R+2):
            X,Y=oddmeas.off(ra,dec,a,d); i=np.unravel_index(int(np.argmin(np.hypot(x-X,y-Y))),x.shape)
            if area[i] and np.hypot(x[i]-X,y[i]-Y)<.2: S.append((s,e))
        out.append(dict(number=q['number'],entries=len(S),sum_mJy=round(sum(s for s,_ in S),1),error_mJy=round(sum(e*e for _,e in S)**.5,1))); print(out[-1],flush=True)
    with open('odd_shapes_nvss_catalog.csv','w',newline='',encoding='utf-8') as t: w=csv.DictWriter(t,list(out[0])); w.writeheader(); w.writerows(out)
