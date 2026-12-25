"""Follows an optical ridge on the sky and measures the radio light on it. The chance level comes from copies of the same shape moved and turned at random nearby."""
import numpy as np, healpy as hp, os, gridpic, ridge, hips; from scipy import ndimage as nd
C='.cache/'; V=np.load(C+'coarse_V.npy',mmap_mode='r').reshape(-1); W=np.load(C+'coarse_W.npy',mmap_mode='r').reshape(-1); M={k:np.load(C+f'nsns_{k}_o12.npy',mmap_mode='r').reshape(-1) for k in ('oiii','halpha','sii')}
def tosky(P,ra0,de0):
    q,p=np.radians(P[:,0]),np.radians(P[:,1]); D0=np.radians(de0); dn=np.cos(D0)-p*np.sin(D0); return np.degrees(np.radians(ra0)+np.arctan2(q,dn))%360,np.degrees(np.arctan2(np.sin(D0)+p*np.cos(D0),np.hypot(q,dn)))
def field(line,ra0,de0,size,px,sm=1.6,frac=5):
    n=int(size*3600/px); X,Y,A,D=gridpic.radec(ra0,de0,n,px); p=hp.ang2pix(4096,A,D,nest=True,lonlat=True); f=np.asarray(M[line][p],float); f[~np.isfinite(f)]=np.nan; return gridpic.flat(gridpic.clean(f,sm),frac),n*px/3600/2
def path(line,guide,half=.4,px=90.,sm=1.6):
    g=np.array(guide,float); ra0=np.degrees(np.arctan2(np.sin(np.radians(g[:,0])).mean(),np.cos(np.radians(g[:,0])).mean()))%360; de0=g[:,1].mean(); x,y=gridpic.xy(ra0,de0,g[:,0],g[:,1]); size=2*max(np.abs(x).max(),np.abs(y).max())+3; f,h=field(line,ra0,de0,size,px,sm); P=ridge.follow(f,h,np.stack([x,y],1),half=half); return tosky(P,ra0,de0)
def strip(Va,Wa,ra,dec,wc=.08,ws=(.3,.6),shift=0.):
    p,off,i=ridge.profile(None,None,ra,dec,ws[1]+.03+abs(shift)); off=off-shift; w=np.asarray(Wa[p],float); k=w>0; c=k&(np.abs(off)<wc); s=k&(np.abs(off)>ws[0])&(np.abs(off)<ws[1])
    if c.sum()<30 or s.sum()<60: return np.nan,0.
    v=np.asarray(Va[p],float); return v[c].sum()/w[c].sum()-v[s].sum()/w[s].sum(),float(k[np.abs(off)<wc].mean())
def move(ra,dec,a,b,rot):
    U=ridge.unit(ra,dec); c=U.mean(0); c/=np.linalg.norm(c)
    def R(ax,t): ax=ax/np.linalg.norm(ax); K=np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]]); return np.eye(3)+np.sin(t)*K+(1-np.cos(t))*K@K
    U=U@R(c,np.radians(rot)).T; e=np.cross([0,0,1.],c); e/=np.linalg.norm(e); nrt=np.cross(c,e); U=U@R(e,-np.radians(b)).T; c2=R(e,-np.radians(b))@c; n2=np.cross(c2,e); U=U@R(n2,np.radians(a)).T; return np.degrees(np.arctan2(U[:,1],U[:,0]))%360,np.degrees(np.arcsin(np.clip(U[:,2],-1,1)))
def chance(Va,Wa,ra,dec,n=400,reach=8.,away=1.2,seed=0,mincov=.85,maxrot=180.,**k):
    rng=np.random.default_rng(seed); out=[]; tr=0
    while len(out)<n and tr<n*12:
        tr+=1; a,b=rng.uniform(-reach,reach,2); 
        if np.hypot(a,b)<away: continue
        q=move(ra,dec,a,b,rng.uniform(-maxrot,maxrot)); v,c=strip(Va,Wa,*q,**k)
        if np.isfinite(v) and c>mincov: out.append(v)
    return np.array(out)
def prof(Va,Wa,ra,dec,reach=1.,bw=.05):
    p,off,i=ridge.profile(None,None,ra,dec,reach); w=np.asarray(Wa[p],float); v=np.asarray(Va[p],float); k=w>0; b=np.arange(-reach,reach+1e-9,bw); s=np.histogram(off[k],b,weights=v[k])[0]; t=np.histogram(off[k],b,weights=w[k])[0]; return (b[1:]+b[:-1])/2,s/np.maximum(t,1)
def length(ra,dec): U=ridge.unit(ra,dec); return float(np.degrees(np.arccos(np.clip((U[1:]*U[:-1]).sum(1),-1,1))).sum())
