
"""full-quality colour picture of one sky position from Roman's public mosaics: north up, east left"""
import os,sys,re,numpy as np,cv2,pickle; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import roman; from roman import *
PX=0.055; _idx={}; CD=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','roman','planes'); os.makedirs(CD,exist_ok=True)
def index(pr):
    if pr not in _idx:
        f=f'{CD}/idx_{pr}.pkl'
        if os.path.exists(f): _idx[pr]=pickle.load(open(f,'rb'))
        else:
            P,K,_=s3list('stpubdata',f'roman/public/{pr}/L3/'); M={}
            for k,s in K:
                if k.endswith('_coadd.asdf'): a=k.split('/')[-1].split('_'); M.setdefault(a[3],{}).setdefault(a[4],[]).append((s,k))
            _idx[pr]=M; pickle.dump(M,open(f,'wb'))
    return _idx[pr]
def tan(ra,dec,ra0,dec0):
    a,d,a0,d0=map(np.radians,(ra,dec,ra0,dec0)); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0); return np.degrees(np.cos(d)*np.sin(a-a0)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)
def geom(y):
    if 'x_ref:' in y:
        a=y.rfind('x_ref:'); s=y[max(0,a-3500):a+400]; f=lambda k:float(re.findall(k+r': (-?[\d.e+-]+)',s)[-1]); rm=re.findall(r'rotation_matrix:\s+- \[([^\]]+)\]',s)[-1]; return dict(x=f('x_ref'),y=f('y_ref'),ra=f('ra_ref'),dec=f('dec_ref'),sx=float(rm.split(',')[0]),ps=f('pixel_scale_ref'))
    raise ValueError('no wcs')
def plane(key,x0,x1,y0,y1):
    """background-subtracted piece of a mosaic, with the noise level"""
    a,y,_=load(key); a=a.astype('f4'); g=a[::9,::9]; g=g[np.isfinite(g)&(g!=0)]; m=np.median(g); s=1.4826*np.median(np.abs(g-m)); g=g[np.abs(g-m)<3*s]
    t=np.full((y1-y0,x1-x0),np.nan,'f4'); xa,ya,xb,yb=max(0,x0),max(0,y0),min(5000,x1),min(5000,y1); t[ya-y0:yb-y0,xa-x0:xb-x0]=a[ya:yb,xa:xb]; return t,float(np.median(g)),float(g.std())
def cut(pr,ra,dec,size,filts,cell=None,x=None,y=None):
    """size in arcsec; returns list of (image, sky, noise), north up east left"""
    M=index(pr); h=int(round(size/PX/2)); f0=filts[0]; key=max(M[cell][f0])[1]; hh,i=head(key); g=geom(hh[:i].decode(errors='replace')); X,Y=tan(ra,dec,g['ra'],g['dec']); px=int(round(g['sx']*X/g['ps']+g['x'])); py=int(round(Y/g['ps']+g['y'])); out=[]
    tag=f'{CD}/{pr}_{cell}_{ra:.5f}_{dec:.5f}_{size}_'
    for f in filts:
        fn=tag+f+'.npz'
        if os.path.exists(fn): q=np.load(fn); out.append((q['a'],float(q['m']),float(q['s']))); continue
        a,m,s=plane(max(M[cell][f])[1],px-h,px+h,py-h,py+h); a=np.flipud(a); a=a if g['sx']<0 else np.fliplr(a); np.savez(fn,a=a,m=m,s=s); out.append((a,m,s))
    return out
WT={'f062':2.2,'f087':1.6,'f106':1.3,'f129':1.12,'f146':1.12,'f158':1.0,'f184':.95,'f213':.95}
def rgb(P,filts,out=800,Q=7.,k=5.,div=16.,peak=None,sat=1.15,cs=1.6,bg='sky',gain=None,black=.6,smooth=0.,gam=1.):
    """natural-looking colour: brightness from all bands (sharp), hue from slightly smoothed bands. filts order = R,G,B or R,B (green is then their mean)"""
    C=[]
    for (a,m,s),f in zip(P,filts):
        w=WT[f]*(gain or {}).get(f,1.); 
        if bg=='local': m=np.nanpercentile(a,15)
        a=np.nan_to_num((a-m)*w); a=cv2.GaussianBlur(a,(0,0),smooth) if smooth else a; C.append((a,s*w))
    if len(C)==2: C=[C[0],((C[0][0]+C[1][0])/2,(C[0][1]+C[1][1])/3),C[1]]
    n=np.mean([s for _,s in C])/1.5; I=np.stack([a for a,_ in C],-1); r=lambda X:cv2.resize(X,(out,out),interpolation=cv2.INTER_AREA if X.shape[0]>out else cv2.INTER_CUBIC)
    L=r(I.mean(-1))-black*n; H=np.stack([r(cv2.GaussianBlur(I[...,j],(0,0),cs)) for j in range(3)],-1); Hm=np.maximum(H.mean(-1),n*1.2); hue=np.clip(H/Hm[...,None],0,3); w=np.clip((Hm-n*1.2)/(4*n),0,1)[...,None]; hue=1+(hue-1)*sat*w
    c=out//2; q=out//9; pk=peak or np.percentile(L[c-q:c+q,c-q:c+q],98); st=max(k*n,pk/div); v=np.arcsinh(Q*np.maximum(L,0)/st)/np.arcsinh(Q*pk/st)
    X=v[...,None]*hue*.92+.015; mx=X.max(-1,keepdims=True); X=np.where(mx>1,X/mx+(1-1/mx)*.25,X); return (np.clip(X,0,1)**gam*255).astype('u1')

def lrgb(P,filts,Lw,hue,out=800,Q=7.,k=3.2,div=14.,peak=None,sat=1.1,cs=1.3,black=.5,gam=1.,bal=None,lum=.95,bg='sky',pk_q=98,cbox=9,gmix=.42):
    """picture with brightness from the deepest bands (Lw: band->weight) and colour from three bands (hue=(R,G,B)); bal: band->white-balance factor"""
    D={}
    for (a,m,s),f in zip(P,filts):
        if bg=='local': m=np.nanpercentile(a,15)
        D[f]=(np.nan_to_num(a-m).astype('f4'),s)
    r=lambda X:cv2.resize(X,(out,out),interpolation=cv2.INTER_AREA if X.shape[0]>out else cv2.INTER_CUBIC)
    n=1/np.sqrt(sum(1/(D[f][1]/w)**2 for f,w in Lw.items() if w)) if False else np.sqrt(sum((w*D[f][1])**2 for f,w in Lw.items()))
    L=r(sum(w*D[f][0] for f,w in Lw.items()))-black*n
    H=[];S=[]
    for f in hue:
        b=(bal or {}).get(f,1.); H.append(r(cv2.GaussianBlur(D[f][0]*b,(0,0),cs))); S.append(D[f][1]*b/(3.5*cs)**1)
    H=[H[0],(1-gmix)*H[1]+gmix*H[2],H[2]]; H=np.stack(H,-1); hs=np.sqrt(np.mean(np.square(S))); Hm=H.mean(-1); w=np.clip((Hm-2*hs)/(8*hs),0,1)[...,None]; q=np.clip(H/np.maximum(Hm,2*hs)[...,None],0,2.4); q=1+(q-1)*sat*w
    c=out//2; g=out//cbox; pk=peak or np.percentile(L[c-g:c+g,c-g:c+g],pk_q); st=max(k*n,pk/div); v=np.arcsinh(Q*np.maximum(L,0)/st)/np.arcsinh(Q*pk/st)
    X=v[...,None]*q*lum+.018; mx=X.max(-1,keepdims=True); X=np.where(mx>1,X/mx+(1-1/mx)*.35,X); return (np.clip(X,0,1)**gam*255).astype('u1')
def balance(pr,cell,filts,thr=12,skip=None):
    """white balance: factor per band that makes the median galaxy in one mosaic cell neutral"""
    A=[]
    for f in filts:
        a,y,_=load(max(index(pr)[cell][f])[1]); a=a[1000:4000,1000:4000].astype('f4'); g=a[::7,::7]; g=g[np.isfinite(g)&(g!=0)]; m=np.median(g); s=1.4826*np.median(np.abs(g-m)); A.append((cv2.GaussianBlur(np.nan_to_num(a-m),(0,0),2),s/4))
    ok=np.all([a>thr*s for a,s in A],0); R=np.array([a[ok] for a,_ in A]); r=np.median(R/R.mean(0),1); return dict(zip(filts,(1/r)/np.mean(1/r))),int(ok.sum())
