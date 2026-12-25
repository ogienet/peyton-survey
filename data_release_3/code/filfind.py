"""Finds long thin features in the LoTSS DR3 radio map (compact sources removed) that run along the same line as [O III], H-alpha or [S II] light (NSNS DR0.2).
Each map is filtered with a line-shaped template at 36 angles; the answer at each angle is divided by its own scatter, so stripes in the noise count for less."""
import os, numpy as np, healpy as hp; from scipy import ndimage as nd, fft as sf
C=os.path.join(os.path.dirname(os.path.abspath(__file__)),'.cache/')
PX=90.; N=576; NA=36
def lonlat(ra,dec,n=N,px=PX):
    g=(np.arange(n)-(n-1)/2)*px/3600; X,Y=np.meshgrid(-g,g); r=np.radians(X); q=np.radians(Y); a0,d0=np.radians(ra),np.radians(dec); den=np.cos(d0)-q*np.sin(d0)
    return X,Y,np.degrees(a0+np.arctan2(r,den))%360,np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den)))
def smooth(v,w,s): a=nd.gaussian_filter(v*w,s,truncate=3); b=nd.gaussian_filter(w,s,truncate=3); return a/np.maximum(b,1e-3),b
def band(v,w,lo=1.1,hi=13.):
    """keep features between a few arcminutes and about half a degree; clip what sticks out"""
    a,b=smooth(v,w,lo); ok=b>.15; c,_=smooth(np.where(ok,a,0),ok.astype(np.float32),hi); d=np.where(ok,a-c,0); s=1.48*np.median(np.abs(d[ok])) if ok.any() else 1; d=np.clip(d,-4*s,4*s)/max(s,1e-9); return d.astype(np.float32),ok
def kernels(n=N,L=15.,wd=2.2):
    y,x=np.mgrid[0:n,0:n]-n//2; K=[]
    for k in range(NA):
        t=np.pi*k/NA; u=x*np.cos(t)+y*np.sin(t); v=-x*np.sin(t)+y*np.cos(t); g=np.exp(-.5*(u/L)**2)*(1-(v/wd)**2)*np.exp(-.5*(v/wd)**2); g-=g.sum()/g.size; g/=np.sqrt((g**2).sum()); K.append(sf.rfft2(sf.ifftshift(g.astype(np.float32))))
    return np.stack(K)
KF=None
def respond(d,ok,loc=60.):
    """answer of the line filter at every angle, in units of its own local scatter"""
    global KF
    if KF is None: KF=kernels()
    R=sf.irfft2(sf.rfft2(d)[None]*KF,s=d.shape,workers=2).astype(np.float32); w=ok.astype(np.float32); den=nd.gaussian_filter(w,loc,truncate=2.5); out=np.empty_like(R); cov=nd.gaussian_filter(w,6.)
    for k in range(NA):
        s=1.25*nd.gaussian_filter(np.minimum(np.abs(R[k]),4*np.median(np.abs(R[k][ok]))+1e-6)*w,loc,truncate=2.5)/np.maximum(den,1e-3); out[k]=np.where(ok&(cov>.6),R[k]/np.maximum(s,1e-6),0)
    return out
def radio(V,W,ra,dec):
    X,Y,A,D=lonlat(ra,dec); p=hp.ang2pix(4096,A,D,nest=True,lonlat=True); w=np.minimum(W[p],64).astype(np.float32)/64; v=np.where(W[p]>0,V[p]/np.maximum(W[p],1),0).astype(np.float32); return v,w,p
def optical(M,p):
    f=M[p].astype(np.float32); bad=~np.isfinite(f); f=np.where(bad,0,f); med=nd.median_filter(f,5); r=f-med; s=1.48*np.median(np.abs(r[~bad])) if (~bad).any() else 1; bad|=np.abs(r)>4*s; bad=nd.binary_dilation(bad&(np.abs(r)>8*s))|bad; return np.where(bad,0,f),(~bad).astype(np.float32)
def pair(SR,SO):
    """the weaker of the two answers, allowing the optical ridge to sit up to 5 arcmin away and to be turned by up to 5 degrees"""
    m=nd.maximum_filter(SO,size=(1,7,7)); m=np.maximum(m,np.maximum(np.roll(m,1,0),np.roll(m,-1,0))); return np.minimum(SR,m)
def peaks(J,thr,X,Y,A,D,other=(),edge=12,sep=14):
    v=J.max(0); a=J.argmax(0); q=(v==nd.maximum_filter(v,size=2*sep+1))&(v>thr); q[:edge]=q[-edge:]=0; q[:,:edge]=q[:,-edge:]=0; r,c=np.nonzero(q); return [(A[i,j],D[i,j],float(v[i,j]),int(a[i,j]),*[float(o[a[i,j],i,j]) for o in other]) for i,j in zip(r,c)]
