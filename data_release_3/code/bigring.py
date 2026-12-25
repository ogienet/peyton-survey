"""Looks for large faint rings in the averaged sky map of coarse.py. The circle is cut into 16 sectors; each counts by how much it outshines the sky
just outside and the inside of the circle, whichever is brighter. Score: the 4th lowest of the 16 sectors over the usual scatter of that number at the same radius."""
import numpy as np, numba as nb, healpy as hp, coarse
NS=16; PX=48.
RAD=np.array([4.,5.,6.3,8.,10.,12.6,16.,20.,25.,32.,40.,50.])       # arcmin
def plan():
    ring=[];out=[];mid=[]
    for r in RAD*60/PX:
        def circ(rr,sp):
            n=max(3,int(round(2*np.pi*rr/NS/sp))); th=(np.arange(NS*n)+.5)/(NS*n)*2*np.pi; return th,np.arange(NS*n)//n
        sp=max(1.2,r*.06); th,k=circ(r,sp); ring.append(np.array([(np.sin(t)*r*q,np.cos(t)*r*q,s) for t,s in zip(th,k) for q in (.92,1.,1.08)]))
        th,k=circ(r*1.35,sp*1.4); out.append(np.array([(np.sin(t)*r*q,np.cos(t)*r*q,s) for t,s in zip(th,k) for q in (1.3,1.45)]))
        g=np.arange(-.62*r,.62*r+1e-6,max(1.,r*.11)); Y,X=np.meshgrid(g,g); m=np.hypot(X,Y)<=.62*r; mid.append(np.stack([Y[m],X[m],0*X[m]],1))
    def pack(L): i=np.cumsum([0]+[len(a) for a in L]); a=np.concatenate(L); return i.astype(np.int64),np.round(a[:,0]).astype(np.int64),np.round(a[:,1]).astype(np.int64),a[:,2].astype(np.int64)
    return pack(ring),pack(out),pack(mid)
P=plan()
@nb.njit(cache=True)
def score(img,ys,xs,ring,out,mid,nr):
    S=np.full((len(ys),nr),np.nan,np.float32); C=S.copy(); a=np.zeros(16);b=np.zeros(16);ca=np.zeros(16);cb=np.zeros(16);d=np.zeros(16); H,W=img.shape
    for i in range(len(ys)):
        y=ys[i];x=xs[i]
        for j in range(nr):
            a[:]=0;b[:]=0;ca[:]=0;cb[:]=0; tot=ring[0][j+1]-ring[0][j]; bad=0
            for q in range(ring[0][j],ring[0][j+1]):
                yy=y+ring[1][q]; xx=x+ring[2][q]
                if yy<0 or xx<0 or yy>=H or xx>=W: bad+=1; continue
                v=img[yy,xx]
                if v==v: a[ring[3][q]]+=v; ca[ring[3][q]]+=1
                else: bad+=1
            if bad*10>tot: continue
            for q in range(out[0][j],out[0][j+1]):
                yy=y+out[1][q]; xx=x+out[2][q]
                if yy<0 or xx<0 or yy>=H or xx>=W: continue
                v=img[yy,xx]
                if v==v: b[out[3][q]]+=v; cb[out[3][q]]+=1
            c=0.;n=0
            for q in range(mid[0][j],mid[0][j+1]):
                yy=y+mid[1][q]; xx=x+mid[2][q]
                if yy<0 or xx<0 or yy>=H or xx>=W: continue
                v=img[yy,xx]
                if v==v: c+=v; n+=1
            if n==0: continue
            c/=n; k=0
            for s in range(16):
                if ca[s]>0 and cb[s]>0: d[k]=a[s]/ca[s]-max(b[s]/cb[s],c); k+=1
            if k<12: continue
            e=np.sort(d[:k]); S[i,j]=e[k//4-1]; C[i,j]=e[k//2]
    return S,C
def field(V,W,ra,dec,size=7.5,sm=1.2): return coarse.view(V,W,ra,dec,size,px=PX,sm=sm)
def job(a):
    V,W,n,order=G['V'],G['W'],*a; ra0,de0=[float(x) for x in hp.pix2ang(2**order,n,nest=True,lonlat=True)]; size=58.6/2**order*1.45+2.9; f=field(V,W,ra0,de0,size)
    if np.isfinite(f).mean()<.05: return []
    f=np.clip(f,-.3,.6); N=f.shape[0]; g=np.arange(3,N-3,2); yy,xx=np.meshgrid(g,g,indexing='ij'); ys,xs=yy.ravel(),xx.ravel()
    X=-(xs-(N-1)/2)*PX/3600; Y=(ys-(N-1)/2)*PX/3600; r=np.radians(X); q=np.radians(Y); d0=np.radians(de0); den=np.cos(d0)-q*np.sin(d0); ra=np.degrees(np.radians(ra0)+np.arctan2(r,den))%360; de=np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den)))
    k=hp.ang2pix(2**order,ra,de,nest=True,lonlat=True)==n; ys,xs,ra,de=ys[k],xs[k],ra[k],de[k]; S,C=score(f.astype(np.float32),ys,xs,*P,len(RAD)); return [(ra,de,S,C,n)]
G={}
