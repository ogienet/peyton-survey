"""Finds rings in the LoTSS DR3 preview pictures.
For every spot and every radius the circle is cut into 12 sectors. A sector counts by how much brighter it is than the sky just outside it
and than the middle of the circle, whichever is brighter. The score is the third-lowest of the 12 sectors, in units of the local noise.
So one or two gaps are allowed, but a few bright sources on a circle are not enough."""
import os, numpy as np, numba as nb, healpy as hp, rlib
NS=12
def plan(radii,px,width,gap_out,step):
    """sample offsets in pixels for the ring, the zone outside and the middle, for every radius"""
    ring=[];out=[];mid=[]
    for r in radii:
        n=max(2,int(round(2*np.pi*r/NS/step))); th=(np.arange(NS*n)+.5)/(NS*n)*2*np.pi; k=np.arange(NS*n)//n
        off=np.arange(-width/2+step/4,width/2,step/2) if width>step/2 else np.array([0.])
        R=[(np.sin(t)*(r+o),np.cos(t)*(r+o),s) for t,s in zip(th,k) for o in off]; ring.append(np.array(R))
        ro=r+gap_out; n2=max(2,int(round(2*np.pi*ro/NS/step))); th=(np.arange(NS*n2)+.5)/(NS*n2)*2*np.pi; k=np.arange(NS*n2)//n2
        out.append(np.array([(np.sin(t)*(ro+o),np.cos(t)*(ro+o),s) for t,s in zip(th,k) for o in (-step/2,step/2)]))
        ri=max(step*.75,r-gap_out); g=np.arange(-ri,ri+1e-6,step*.75); Y,X=np.meshgrid(g,g); q=np.hypot(X,Y); lo=0 if r<2.2*gap_out else .3*r
        m=(q<=ri)&(q>=lo); mid.append(np.stack([Y[m],X[m],np.zeros(m.sum())],1))
    def pack(L):
        i=np.cumsum([0]+[len(a) for a in L]); a=np.concatenate(L); return i.astype(np.int64),np.round(a[:,0]/px).astype(np.int64),np.round(a[:,1]/px).astype(np.int64),a[:,2].astype(np.int64)
    return pack(ring),pack(out),pack(mid)
@nb.njit(fastmath=True,cache=True)
def score(img,sig,ys,xs,ring,out,mid,nr,fac,rank):
    n=len(ys); S=np.full((n,nr),-9.0,np.float32); C=np.zeros((n,nr),np.float32); st=img.shape[1]
    a=np.zeros(12); b=np.zeros(12); ca=np.zeros(12); cb=np.zeros(12); d=np.zeros(12); buf=np.zeros(4096)
    for i in range(n):
        y=ys[i]; x=xs[i]; s0=sig[y,x]
        if not (s0>0): continue
        for j in range(nr):
            a[:]=0;b[:]=0;ca[:]=0;cb[:]=0; bad=0
            for q in range(ring[0][j],ring[0][j+1]):
                v=img[y+ring[1][q],x+ring[2][q]]
                if v==v: a[ring[3][q]]+=v; ca[ring[3][q]]+=1
                else: bad+=1
            if bad*4>ring[0][j+1]-ring[0][j]: continue
            for q in range(out[0][j],out[0][j+1]):
                v=img[y+out[1][q],x+out[2][q]]
                if v==v: b[out[3][q]]+=v; cb[out[3][q]]+=1
            m=0
            for q in range(mid[0][j],mid[0][j+1]):
                v=img[y+mid[1][q],x+mid[2][q]]
                if v==v and m<4096: buf[m]=v; m+=1
            if m==0: continue
            c=np.median(buf[:m]); sm=0.
            for k in range(12):
                u=a[k]/ca[k] if ca[k]>0 else -9.; o=b[k]/cb[k] if cb[k]>0 else 0.
                d[k]=u-max(o,c); sm+=u
            e=np.sort(d); S[i,j]=e[rank]/(s0*fac[j]); C[i,j]=e[6]/(s0*fac[j])
    return S,C
CH={'low':dict(px=6.0,width=14.0,gap=26.0,step=12.0,beam=20.0,radii=np.array([28,34,41,49,59,71,85,102,122,147.])),
    'high':dict(px=5.0,width=8.0,gap=13.0,step=7.0,beam=9.0,radii=np.array([13,16,19,23,28,34,41,49,59.]))}
for c in CH.values():
    c['plan']=plan(c['radii'],c['px'],c['width'],c['gap'],c['step']); A=2*np.pi*c['radii']/NS*max(c['width'],c['beam']*.6); c['fac']=1/np.sqrt(np.maximum(1,A/(1.133*c['beam']**2)))
def noise(img,b=40):
    """local noise from the middle half of the values in blocks of 4 arcminutes or so"""
    h,w=img.shape; H,W=-(-h//b),-(-w//b); s=np.full((H,W),np.nan,np.float32)
    for i in range(H):
        for j in range(W):
            v=img[i*b:(i+1)*b,j*b:(j+1)*b]; v=v[np.isfinite(v)]
            if len(v)>b*b//4: q=np.percentile(v,[16,50]); s[i,j]=max(q[1]-q[0],.012)
    return np.repeat(np.repeat(s,b,0),b,1)[:h,:w]
def find(npix,ch,sign=1,smin=1.0,add=None,order=6):
    """all rings of one order-6 sky tile: list of (ra, dec, radius, score, median score, noise)"""
    c=CH[ch]; ra0,de0=hp.pix2ang(2**order,npix,nest=True,lonlat=True); mar=(c['radii'][-1]+c['gap']+12)/60
    size=82+2*mar; f=rlib.field(ch,float(ra0),float(de0),size,c['px'])
    if not np.isfinite(f).any(): return []
    if add is not None: f=add(f,float(ra0),float(de0),c)
    f=sign*f; n=f.shape[0]; sg=noise(f); m=int(np.ceil(mar*60/c['px'])); g=np.arange(m,n-m,2); yy,xx=np.meshgrid(g,g,indexing='ij'); ys=yy.ravel(); xs=xx.ravel()
    X=-(xs-(n-1)/2)*c['px']/3600; Y=(ys-(n-1)/2)*c['px']/3600; ra,de=untan(X,Y,ra0,de0)
    k=(hp.ang2pix(2**order,ra,de,nest=True,lonlat=True)==npix)&np.isfinite(sg[ys,xs])
    if not k.any(): return []
    ys,xs,ra,de=ys[k],xs[k],ra[k],de[k]
    S,C=score(f,sg,ys,xs,*c['plan'],len(c['radii']),c['fac'],2)
    i,j=np.where(S>smin); o=np.argsort(-S[i,j]); i,j=i[o],j[o]; out=[]; py=[];pp=[];pr=[]
    for a,b in zip(i,j):
        r=c['radii'][b]/c['px']; y,x=ys[a],xs[a]
        if py:
            d=np.hypot(np.array(py)-y,np.array(pp)-x)
            if (d<np.maximum(np.array(pr),r)*1.0+2).any(): continue
        py.append(y);pp.append(x);pr.append(r); out.append((float(ra[a]),float(de[a]),float(c['radii'][b]),float(S[a,b]),float(C[a,b]),float(sg[y,x])))
        if len(out)>=60: break
    return out
def untan(X,Y,ra0,de0):
    r=np.radians(X); q=np.radians(Y); d0=np.radians(de0); den=np.cos(d0)-q*np.sin(d0)
    return np.degrees(np.radians(ra0)+np.arctan2(r,den))%360, np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den)))
