"""What is already known at a position: clusters, nearby galaxies, giant radio galaxies, supernova remnants, rings, strong radio sources."""
import numpy as np, pandas as pd, os
from scipy.spatial import cKDTree
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'.cache/')
def vec(ra,dec): r,d=np.radians(np.asarray(ra,float)),np.radians(np.asarray(dec,float)); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
def chord(am): return 2*np.sin(np.radians(np.asarray(am,float)/60)/2)
RINGS="""J0016+2426 4.118 24.436;J0320+1610 50.039 16.176;J0324+8322 51.210 83.367;J0801+5544 120.265 55.740;J0823+6216 125.924 62.273;J0825+6132 126.260 61.544;J0847+7022 131.784 70.369;J0940+6028 145.213 60.480;J1134+6642 173.740 66.716;J1150+2449 177.585 24.821;J1222+6436 185.544 64.611;J1313+5003 198.446 50.055;J1436+4832 219.081 48.536;J1458+4534 224.557 45.568;J1559+2734 239.971 27.577;J1608+6123 242.141 61.399;J1633+1441 248.434 14.699;J1555+2726(ORC4) 238.853 27.443;RADJ1226+6406 186.594 64.106;RADJ1420+6217 215.017 62.288"""
def load():
    K={}
    c=pd.read_pickle(D+'clusters.pkl'); n=[x.decode().strip() if isinstance(x,bytes) else str(x).strip() for x in c['Name']]; K['cluster3822']=(c.RAJ2000.values,c.DEJ2000.values,np.asarray(c.R500amin,float),n)
    w=pd.read_parquet(D+'known/wh24.parquet').dropna(subset=['zCl','r500']); from astropy.cosmology import Planck18 as P; zg=np.linspace(.01,2.2,400); da=np.interp(w.zCl,zg,P.angular_diameter_distance(zg).value)
    K['wh24']=(w.RAJ2000.values,w.DEJ2000.values,np.degrees(w.r500.values/da)*60,[f'{a.strip()} z{z:.2f} M{m:.1f}' for a,z,m in zip(w.Name,w.zCl,w.M500)])
    g=pd.read_parquet(D+'known/leda.parquet').dropna(subset=['logD25']); K['galaxy']=(g['_RAJ2000'].values,g['_DEJ2000'].values,10**g.logD25.values*.1/2,[f'PGC{int(p)} D{10**d*.1:.1f}' for p,d in zip(g.PGC,g.logD25)])
    a=pd.read_parquet(D+'known/oei23.parquet'); b=pd.read_parquet(D+'known/mostert24.parquet')
    K['giant']=(np.r_[a.RAJ2000,b.RAJ2000],np.r_[a.DEJ2000,b.DEJ2000],np.r_[a.LengthAng,b.LengthAng]/2,[f'Oei23 {x:.1f}arcmin' for x in a.LengthAng]+[f'Mostert24 {x:.1f}arcmin' for x in b.LengthAng])
    s=pd.read_parquet(D+'known/snr.parquet'); K['snr']=(s['_RAJ2000'].values,s['_DEJ2000'].values,s.MajDiam.values/2,list(s.SNR.astype(str)))
    r=[x.split() for x in RINGS.split(';')]; K['ring']=(np.array([float(x[1]) for x in r]),np.array([float(x[2]) for x in r]),np.full(len(r),1.),[x[0] for x in r])
    v=pd.read_parquet(D+'known/nvss_bright.parquet'); k=v['S1.4']>700; K['strong']=(v['_RAJ2000'].values[k],v['_DEJ2000'].values[k],np.clip(3*np.sqrt(v['S1.4'].values[k]/1000),2.5,20),[f'NVSS {x/1000:.1f}Jy' for x in v['S1.4'][k]])
    return {k:(cKDTree(vec(a,b)),np.nan_to_num(np.asarray(r,float)),n) for k,(a,b,r,n) in K.items()}
FAC=dict(cluster3822=1.0,wh24=.5,galaxy=1.3,giant=1.2,snr=1.1,ring=1.0,strong=1.0)
MAXR=dict(cluster3822=60,wh24=12,galaxy=95,giant=20,snr=130,ring=1.5,strong=20)
def annotate(ra,dec,reach_arcmin,K,facs=FAC):
    """for every list the best match: an entry whose own size (times a factor) plus a third of the glow's size covers the position"""
    ra=np.asarray(ra,float); dec=np.asarray(dec,float); V=vec(ra,dec); out={}
    for k,(T,r,n) in K.items():
        res=np.full(len(ra),'',object); sep=np.full(len(ra),np.nan)
        L=T.query_ball_point(V,chord(MAXR[k]))
        for i,l in enumerate(L):
            if not l: continue
            l=np.array(l); d=np.degrees(2*np.arcsin(np.linalg.norm(T.data[l]-V[i],axis=1)/2))*60; q=d/(r[l]*facs[k]+reach_arcmin[i]/3+.15); j=q.argmin()
            if q[j]<1: res[i]=n[l[j]]; sep[i]=d[j]
        out[k]=res; out[k+'_sep']=np.round(sep,2)
    return pd.DataFrame(out)
