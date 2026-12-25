"""Follows a ridge through a picture and measures another map across it."""
import numpy as np, gridpic, coarse, hips, healpy as hp; from scipy import ndimage as nd; from scipy.spatial import cKDTree
def unit(ra,dec): r,d=np.radians(np.asarray(ra,float)),np.radians(np.asarray(dec,float)); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
def trace(f,X,Y,start,stop,half=.6,step=.1,stiff=6.):
    """best path for a bright ridge between two points given in tangent-plane degrees; returns points (x,y). half: how far the path may leave the straight or curved guide"""
    P=np.array(start,float); Q=np.array(stop,float); G=np.array(list(P)+[])
    return None
def follow(f,h,guide,half=.5,step=.05,stiff=8.):
    """f: picture with extent (h,-h,-h,h) in degrees, x to the left; guide: rough points (x,y) along the ridge. Dynamic programming picks the brightest smooth path within `half` degrees of the guide."""
    g=np.asarray(guide,float); s=np.r_[0,np.cumsum(np.hypot(*np.diff(g,axis=0).T))]; t=np.arange(0,s[-1]+1e-6,step); c=np.stack([np.interp(t,s,g[:,0]),np.interp(t,s,g[:,1])],1); c=nd.gaussian_filter1d(c,4,axis=0,mode='nearest'); T=np.gradient(c,axis=0); T/=np.hypot(*T.T)[:,None]; Nn=np.stack([-T[:,1],T[:,0]],1)
    o=np.arange(-half,half+1e-9,.02); n=f.shape[0]; px=2*h/n; q=c[:,None]+o[None,:,None]*Nn[:,None]; v=nd.map_coordinates(np.nan_to_num(f),[(q[...,1]+h)/px-.5,(h-q[...,0])/px-.5],order=1); v=(v-v.mean(1,keepdims=True))/v.std()
    C=v[0].copy(); B=np.zeros(v.shape,int); d=(np.arange(len(o))[:,None]-np.arange(len(o))[None])**2*stiff*.02
    for i in range(1,len(v)): M=C[None]-d; B[i]=M.argmax(1); C=M.max(1)+v[i]
    k=np.empty(len(v),int); k[-1]=C.argmax()
    for i in range(len(v)-1,0,-1): k[i-1]=B[i][k[i]]
    off=nd.gaussian_filter1d(o[k],3); return c+off[:,None]*Nn
def profile(V,W,ra,dec,reach=1.5,bins=None,cut=None):
    """average of an order-12 map (sum V, weight W) in strips parallel to a path; offsets in degrees, positive to the east"""
    U=unit(ra,dec); T=cKDTree(U); cen=U.mean(0); cen/=np.linalg.norm(cen); R=np.degrees(np.arccos(np.clip((U@cen).min(),-1,1)))+reach+.2; p=hp.query_disc(4096,cen,np.radians(R),nest=True); z=np.stack(hp.pix2vec(4096,p,nest=True),-1); d,i=T.query(z,distance_upper_bound=2*np.sin(np.radians(reach)/2)); k=np.isfinite(d)&(i>0)&(i<len(U)-1); p,z,d,i=p[k],z[k],np.degrees(d[k]),i[k]
    a=U[np.maximum(i-1,0)]; b=U[np.minimum(i+1,len(U)-1)]; s=np.sign(np.einsum('ij,ij->i',np.cross(a,b),z-U[i])); east=np.array([-U[0,1],U[0,0],0]); m=len(U)//2; n=np.cross(U[m-1],U[m+1]); sg=1 if (n@np.array([-U[m,1],U[m,0],0]))>0 else -1
    return p,s*sg*d,i
