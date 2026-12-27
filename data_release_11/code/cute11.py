"""Peyton Survey, round eleven: Euclid's pictures (VIS, Y, J, H) and those of the Dark Energy Survey on Euclid's grid (g, r, i, z), around a list of places.
usage: cute11.py LIST.pkl OUT.pkl THREADS HALF BANDS   (LIST: DataFrame with columns id, ra, dec; HALF: half width in pixels of 0.1 arcsec; BANDS: comma list)"""
import sys,os,json,re,time,pickle,threading,numpy as np,concurrent.futures as cf
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code')); from pslib import s3get,s3list
EB='nasa-irsa-euclid-dr1'; T=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_8','code','euclid_tiles.json'))); K=[k for k in T if T[k]['w'][0] is not None]
C=np.array([T[k]['w'][:4] for k in K]); r0,d0=np.radians(C[:,0]),np.radians(C[:,1]); V=np.column_stack([np.cos(d0)*np.cos(r0),np.cos(d0)*np.sin(r0),np.sin(d0)])
LK=threading.Lock(); LS={}; HD={}
def pix(j,ra,de):
    w=T[K[j]]['w']; a,b,a0,b0=map(np.radians,(ra,de,w[0],w[1])); c=np.sin(b0)*np.sin(b)+np.cos(b0)*np.cos(b)*np.cos(a-a0); xi=np.degrees(np.cos(b)*np.sin(a-a0)/c); et=np.degrees((np.cos(b0)*np.sin(b)-np.sin(b0)*np.cos(b)*np.cos(a-a0))/c)
    m=np.array([[w[4] if w[4] is not None else w[8],w[5] or 0.],[w[6] or 0.,w[7] if w[7] is not None else w[9]]]); p=np.linalg.solve(m,[xi,et]); return p[0]+w[2]-1,p[1]+w[3]-1
def where(ra,de):
    v=np.array([np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))]); o=np.argsort(-(V@v))[:6]; best=None
    for j in o:
        x,y=pix(j,ra,de); w=T[K[j]]['w']; m=min(x,y,w[10]-1-x,w[11]-1-y)
        if best is None or m>best[0]: best=(m,int(j),x,y)
    return best
def key(j,band):
    t=K[j]
    with LK:
        if t not in LS:
            _,k,_x=s3list(EB,f'dr1/MER/{t}/'); LS[t]=[a for a,s in k if 'BGSUB-MOSAIC-' in a]
        m=[a for a in LS[t] if f'BGSUB-MOSAIC-{band}_TILE' in a]; k=m[0] if m else None
        if k and k not in HD:
            n=14400; h=s3get(EB,k,(0,n-1)); 
            while h.find(b'END'+b' '*77)<0: n*=2; h=s3get(EB,k,(0,n-1))
            e=h.find(b'END'+b' '*77); off=(e//2880+1)*2880; z=re.search(r'MAGZERO\s*=\s*([-+.\dEe]+)',h[:e].decode('latin1')); u=re.search(r"BUNIT\s*=\s*'([^']*)'",h[:e].decode('latin1')); HD[k]=(off,float(z[1]) if z else None,u[1].strip() if u else '')
    return k
def one(r):
    m,j,x,y=where(r.ra,r.dec); o=dict(tile=K[j],x=x,y=y,edge=m); N=int(T[K[j]]['w'][10])
    xi,yi=int(round(x)),int(round(y)); o['fx'],o['fy']=x-xi,y-yi
    for b in BANDS:
        try:
            k=key(j,b)
            if k is None: o[b]=None; continue
            off,z,u=HD[k]; ya,yb=max(0,yi-H),min(N,yi+H+1); xa,xb=max(0,xi-H),min(N,xi+H+1); q=np.full((2*H+1,2*H+1),np.nan,'f4')
            d=s3get(EB,k,(off+4*N*ya+4*xa,off+4*N*(yb-1)+4*xb-1)); f=np.frombuffer(d[:len(d)//4*4],'>f4')
            for i in range(yb-ya): q[ya-yi+H+i,xa-xi+H:xb-xi+H]=f[i*N:i*N+(xb-xa)]
            q[q==0]=np.nan; o[b]=q*10**(-.4*(z-23.9)) if z is not None else q      # microjanskys per pixel
        except Exception as e: o[b]=None; o['err_'+b]=repr(e)[:100]
    return r.id,o
if __name__=='__main__':
    L=pickle.load(open(sys.argv[1],'rb')); H=int(sys.argv[4]); BANDS=sys.argv[5].split(','); O={}; t=time.time()
    if os.path.exists(sys.argv[2]): O=pickle.load(open(sys.argv[2],'rb')); L=L[~L.id.isin(list(O))]
    L=L.sort_values(['dec','ra'])
    with cf.ThreadPoolExecutor(int(sys.argv[3])) as ex:
        for n,(i,o) in enumerate(ex.map(one,list(L.itertuples()))):
            O[i]=o
            if n%200==199: print(n+1,'of',len(L),round(time.time()-t),'s',flush=True)
    pickle.dump(O,open(sys.argv[2]+'.t','wb'),protocol=5); os.replace(sys.argv[2]+'.t',sys.argv[2]); print('DONE',len(O),'missing',{b:sum(o.get(b) is None for o in O.values()) for b in BANDS},{k:v[1:] for k,v in list(HD.items())[:4]},round(time.time()-t),'s',flush=True)
