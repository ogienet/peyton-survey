"""Finds faint extended glows in the LoTSS DR3 preview pictures, without the AI map.
1. The 6 arcsec picture shows where compact sources are; they are masked. 2. What is left of the 20 arcsec picture is smoothed to about 40 arcsec.
3. Connected areas that stand out by 3.2 times the local noise are measured: size, roundness, brightness, and how the edge compares with the middle."""
import numpy as np, healpy as hp, rlib, os
from scipy import ndimage as nd
PX=6.0
import numba as nb
@nb.njit(cache=True,nogil=True)
def med7(a):
    """running 7 by 7 median of a byte picture"""
    h,w=a.shape; o=np.empty((h,w),np.uint8); r=3; H=np.zeros(256,np.int32)
    for i in range(h):
        H[:]=0; y0=i-r
        for y in range(y0,i+r+1):
            yy=min(max(y,0),h-1)
            for x in range(-r,r+1): H[a[yy,min(max(x,0),w-1)]]+=1
        m=0; lt=0
        while lt+H[m]<=24: lt+=H[m]; m+=1
        o[i,0]=m
        for j in range(1,w):
            xa=min(max(j-r-1,0),w-1); xb=min(j+r,w-1)
            for y in range(y0,i+r+1):
                yy=min(max(y,0),h-1); u=a[yy,xa]; H[u]-=1
                if u<m: lt-=1
                u=a[yy,xb]; H[u]+=1
                if u<m: lt+=1
            while lt>24: m-=1; lt-=H[m]
            while lt+H[m]<=24: lt+=H[m]; m+=1
            o[i,j]=m
    return o
def flux(a):
    f=a.astype(np.float32)/255*1.7-.5; f[a==0]=np.nan; return f
def bgnoise(f,b=50):
    h,w=f.shape; H,W=-(-h//b),-(-w//b); B=np.full((H,W),np.nan,np.float32); S=B.copy()
    for i in range(H):
        for j in range(W):
            v=f[max(0,i*b-b//4):(i+1)*b+b//4:2,max(0,j*b-b//4):(j+1)*b+b//4:2]; v=v[np.isfinite(v)]
            if len(v)>b*b//12: q=np.percentile(v,[16,50]); B[i,j]=q[1]; S[i,j]=q[1]-q[0]
    ok=np.isfinite(S)
    if not ok.any(): return None,None
    if not ok.all():
        ix=nd.distance_transform_edt(~ok,return_distances=False,return_indices=True); B=B[tuple(ix)]; S=S[tuple(ix)]
    yy=(np.arange(h)-b/2+.5)/b; xx=(np.arange(w)-b/2+.5)/b; g=np.meshgrid(np.clip(yy,0,H-1),np.clip(xx,0,W-1),indexing='ij')
    return nd.map_coordinates(B,g,order=1),np.maximum(nd.map_coordinates(S,g,order=1),.012)
def compact(l0,h0,sh,H=None,bh=0):
    med=nd.median_filter(h0,size=7) if H is None else med7(H).astype(np.float32)/255*1.7-.5-bh; pk=(h0-med)>5*sh; strong=(h0>.9)&(med<.45)
    return nd.binary_dilation(pk,iterations=2)|nd.binary_dilation(strong,iterations=3)|nd.binary_dilation((l0>1.1)&(med<.12),iterations=1)
def tilefind(n,order=6,margin=8.0,zmin=3.2,amin=80,save=None):
    ra0,de0=[float(x) for x in hp.pix2ang(2**order,n,nest=True,lonlat=True)]; size=80+2*margin
    L,H=rlib.fields2(ra0,de0,size,PX); l=flux(L); h=flux(H)
    if np.isfinite(l).mean()<.03: return []
    bl,sl=bgnoise(l); bh,sh=bgnoise(h)
    if bl is None or bh is None: return []
    void=~np.isfinite(l); l0=np.nan_to_num(l-bl); h0=np.nan_to_num(h-bh); m=compact(l0,h0,sh,H,bh); w=(~m&~void).astype(np.float32); s=2.5
    den=nd.gaussian_filter(w,s); d=np.where(den>.25,nd.gaussian_filter(l0*w,s)/np.maximum(den,.25),0); sn=sl*20/np.sqrt(20**2+(2.355*s*PX)**2)*1.6; z=d/sn
    lab,k=nd.label(z>zmin); 
    if k==0: return []
    A=np.bincount(lab.ravel(),minlength=k+1); pz=nd.maximum(z,lab,np.arange(k+1)); obj=nd.find_objects(lab); N=l.shape[0]; out=[]
    for i in range(1,k+1):
        if A[i]<amin or pz[i]<4.5: continue
        sl_=obj[i-1]; r=lab[sl_]==i; y0,x0=sl_[0].start,sl_[1].start; f=np.clip(d[sl_],0,None)*r; T=f.sum(); yy,xx=np.mgrid[0:r.shape[0],0:r.shape[1]]; cy,cx=(f*yy).sum()/T,(f*xx).sum()/T
        X=-((cx+x0)-(N-1)/2)*PX/3600; Y=((cy+y0)-(N-1)/2)*PX/3600; q=np.radians([X,Y]); D0=np.radians(de0); dn=np.cos(D0)-q[1]*np.sin(D0)
        ra=np.degrees(np.radians(ra0)+np.arctan2(q[0],dn))%360; de=np.degrees(np.arctan2(np.sin(D0)+q[1]*np.cos(D0),np.hypot(q[0],dn)))
        if hp.ang2pix(2**order,ra,de,nest=True,lonlat=True)!=n: continue
        dy,dx=yy-cy,xx-cx; ff=r/A[i]; a,b,c=(ff*dx*dx).sum(),(ff*dy*dy).sum(),(ff*dx*dy).sum(); e=np.linalg.eigvalsh([[a,c],[c,b]]); R=np.hypot(dx,dy); eq=np.sqrt(A[i]/np.pi); mm=m[sl_]; g=l0[sl_]; good=r&~mm
        sat=((g>1.1)&r).sum()/A[i]; sb=np.median(g[good]) if good.any() else np.nan; hs=np.median(h0[sl_][good]) if good.any() else np.nan; loc=float(np.median(sl[sl_][r]))
        inn=(R<.5*eq)&~mm; oo=(R>.6*eq)&(R<1.05*eq)&~mm; rim=(g[oo].mean()-g[inn].mean())/loc if inn.sum()>3 and oo.sum()>8 else np.nan
        dz=d[sl_]; ii=R<.4*eq; o2=(R>.65*eq)&(R<.95*eq)&r; rimd=(dz[o2].mean()-dz[ii].mean())/sn[sl_][r].mean() if ii.sum()>2 and o2.sum()>5 else np.nan
        # brightest radio light close by: marks lobes and halos of strong sources
        ys,xs=slice(max(0,y0-15),y0+r.shape[0]+15),slice(max(0,x0-15),x0+r.shape[1]+15); big=nd.binary_opening(l0[ys,xs]>1.1,iterations=2).sum()
        out.append((ra,de,float(pz[i]),A[i]*PX*PX/3600,eq*PX,float(np.sqrt(max(e[0],0)/e[1])) if e[1]>0 else 0.,float(A[i]/(np.pi*np.percentile(R[r],97)**2+1)),float(sat),float(mm[r].mean()),float(sb),float(hs),float(rim),float(rimd),loc,int(big),int(n)))
    if save is not None: save(n,dict(z=z.astype(np.float16)))
    return out
COL=['ra','dec','peak','area','eq','axr','fill','sat','masked','sb','hsb','rim','rimd','noise','bignear','tile']
def job(n):
    try: return n,tilefind(int(n)),''
    except Exception as e: return n,[],repr(e)[:100]
