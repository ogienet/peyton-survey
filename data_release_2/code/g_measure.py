# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""The functions that measured and drew the rings, as they stood in the notebook at the end. They read these names, which the notebook fills first:
SA[i] = {'tile','x','y','h','b': {'VIS','NIR-Y','NIR-J','NIR-H'}}: the four pictures of galaxy i (microjansky per pixel of 0.1 arcsec, north up, east left); SB: larger frames where the ring needs them;
RG[i] = {'p': [x, y, half-axis in pixels, axis ratio, angle], 'm': measures}: its first ring, RGn[i]: its final ring; C2[i]: its first core, C2n[i]: its final core, kindn[i]: place of the core;
RGo, C2, KDm: the rings, cores and places of the core before the last refinement; CO: colors; EV: surroundings of each galaxy;
ei: catalog rows (id, ra, dec); EC: the index of the picture tiles; hd: headers of the tiles; tag, num, n2t, T2I: work names, Peyton numbers and how they belong together.
refit2 moves an ellipse onto the crest of the ring; cov2 says which share of the ring it follows; best2 finds the catalog entry of the core; study2 counts neighbors; linpic2 draws the color pictures."""
import re, numpy as np, cv2, pandas as pd
from scipy.integrate import quad
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from PIL import Image
import ringfit, ringfit2
from pslib import s3get

BD = ('VIS', 'NIR-Y', 'NIR-J', 'NIR-H')
ZP = {'VIS': 24.5, 'NIR-Y': 29.8, 'NIR-J': 30.1, 'NIR-H': 30.0}   # zero points
WB = {'VIS': 2.6, 'NIR-Y': 1.22, 'NIR-J': 1.0, 'NIR-H': 0.82}   # weights of the bands in the color pictures
KP = {}   # kiloparsecs per arcsecond, filled as needed
PH = np.linspace(0, 2*np.pi, 72, endpoint=False); RO = np.arange(.45, 1.66, .03)   # directions and radii (in units of the ellipse) at which the crest is looked for
edges = np.array([10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 150.0, 200.0])   # distance bins of the neighbor counts, kiloparsecs

def off(key):
    if key in hd: return hd[key]
    h=s3get(EC.EB,key,(0,28799)).decode('latin1'); n=(h.find('END'+' '*77)//2880+1)*2880; g=lambda n_:(lambda m:float(m[1]) if m else None)(re.search(r'\b'+n_+r'\s*=\s*([-+.\dEe]+)',h)); hd[key]=(n,int(g('NAXIS1')),int(g('NAXIS2')),{k:g(k) for k in ('CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD2_2','CDELT1','CDELT2','ZEROPT','MAGZERO')}); return hd[key]

def stamps(ra,de,h):
    b_=EC.where(ra,de); _,j_,x_,y_=b_; tl=EC.K[j_]; t_=EC.T[tl]; S_={}
    for f in BD:
        if f not in t_: S_[f]=None; continue
        try: o_,n1,n2,hh=off(t_[f]); a_=EC.grab(t_[f],o_,x_,y_,h,n1,n2); z_=hh['MAGZERO'] or ZP[f]; S_[f]=np.flipud(a_)*10**(-.4*(z_-23.9))
        except Exception as e: S_[f]=None; print(ra,de,f,repr(e)[:80])
    return dict(tile=tl,x=x_,y=y_,h=h,b=S_)

def edgev(a): e=np.concatenate([a[:8].ravel(),a[-8:].ravel(),a[:,:8].ravel(),a[:,-8:].ravel()]); return e[e!=0]

def padstamp(s,n):
    """add a border at the level of the sky where a cutout ends at the edge of a mosaic"""
    b={}
    for k,v in s['b'].items():
        if v is None: b[k]=None; continue
        v=np.nan_to_num(v); e=edgev(v); b[k]=np.pad(v,n,constant_values=float(np.percentile(e,30)) if e.size else 0.)
    return dict(s,b=b,h=s['h']+n,pad=s.get('pad',0)+n)

def fixframe2(i,k=2.72):
    s=SB.get(i) or SA[i]; d=s['h']-SA[i]['h']; p=RGn[i]['p']; r=max(26,k*p[2])+2; N_=2*s['h']; lack=max(0,r-(p[0]+d),r-(p[1]+d),(p[0]+d+r)-N_,(p[1]+d+r)-N_); return int(np.ceil(lack)) if lack>0 else 0

def localfit(g,ns,p0,da=.22,ds=.3,seed=3):
    """refine an ellipse close to a given one"""
    L=np.arcsinh(g/(4*ns)).astype('f8'); rng=np.random.default_rng(seed); p0=np.array(p0,float); S=lambda T:ringfit2.score(L,T,ringfit2.CT,ringfit2.ST)-2.*np.maximum(0,np.abs(np.log(T[:,2]/p0[2]))-da)-1.5*np.maximum(0,np.hypot(T[:,0]-p0[0],T[:,1]-p0[1])/p0[2]-ds)-1.*np.maximum(0,np.abs(T[:,3]-p0[3])-.25); best=None
    for rep in range(4):
        p=p0.copy(); s=S(p[None])[0]; w=np.array([.12*p[2],.12*p[2],.09*p[2],.1,.35])
        for it in range(30):
            T=p+rng.normal(size=(260,5))*w; T[:,2]=np.maximum(T[:,2],2.5); T[:,3]=np.clip(T[:,3],.22,1.); sc=S(T); j=sc.argmax()
            if sc[j]>s: s=sc[j]; p=T[j]
            else: w=w*.75
        if best is None or s>best[0]: best=(float(s),[float(v) for v in p])
    return best

def setfit(i,p,s,m,src):
    p=list(map(float,p)); p[2]*=m['ridge']; p[4]=float(np.mod(p[4],np.pi)); FIN[i]=dict(src=src,s=s,p=p,m={**m,'ridge':1.}); RG[i]=dict(mode=src,p=p,s=s,m=dict(ridge=1.,closed=m['closed'],hole=m['hole'],edge=m['edge'],sn=m['sn'])); C2[i]=core2(i,p); CO[i]=colors(i)

def hintfit(t,u,v,a_,q_,ang,r,da=.12,ds=.15):
    i=T2I[t]; x0,y0,r=corner(i,r); c=C2[i]; core_=(c['x'],c['y']) if np.isfinite(c['x']) and c['r90']>=2 else None; g,ns=ringfit2.prep(SA[i]['b']['VIS'],core_); s,p=localfit(g,ns,[x0+2*r*u,y0+2*r*v,a_,q_,np.radians(ang)],da=da,ds=ds); m=ringfit2.measure(g,ns,p); setfit(i,p,s,m,'hint'); return i

def visimg(i,a):
    s=SB.get(i) or SA[i]; d=s['h']-SA[i]['h']; im=np.nan_to_num(s['b']['VIS'].astype('f4')); q_=s.get('pad',0); sm=float(np.clip(.055*a,.9,2.2)); g=cv2.GaussianBlur(im,(0,0),sm); e=edgev(g[q_:g.shape[0]-q_,q_:g.shape[1]-q_]); m=np.percentile(e,40); ns=1.4826*np.median(np.abs(e-np.median(e))); return g-m,d,ns

def visimg2(i,a):
    """visible picture, a little smoothed, sky taken off; where the core is not in the middle of the ring its round light is taken off too (at each distance from the core the level that 30% of the pixels stay below)"""
    c=C2n[i]; has=(c['r90']>=3 or KDm[i]!='no clear core') and np.isfinite(c.get('x',np.nan)) and tag[i]!=n2t[390]; p=RGo[i]['p']; cc,z=np.cos(p[4]),np.sin(p[4]); rk=RGo[i]['m']['ridge']; o=np.hypot(((c['x']-p[0])*cc+(c['y']-p[1])*z)/(p[2]*rk),(-(c['x']-p[0])*z+(c['y']-p[1])*cc)/(p[2]*p[3]*rk)) if has else np.nan
    s=SB.get(i) or SA[i]; d=s['h']-SA[i]['h']; im=np.nan_to_num(s['b']['VIS'].astype('f4')); q_=s.get('pad',0); sm=float(np.clip(.055*a,.9,2.2)); g=cv2.GaussianBlur(im,(0,0),sm); e=edgev(g[q_:g.shape[0]-q_,q_:g.shape[1]-q_]); m=np.percentile(e,40); ns=1.4826*np.median(np.abs(e-np.median(e))); g=g-m
    if has and o>=.25:
        yy,xx=np.indices(g.shape); r=np.hypot(xx-c['x']-d,yy-c['y']-d); b=r.astype(int); mxr=int(min(b.max(),3.2*a+20)); prof=np.array([np.percentile(g[b==k],30) if (b==k).sum()>5 else 0. for k in range(mxr+1)]); g=g-np.interp(r,np.arange(mxr+1)+.5,prof,right=0.)
    return g,d,ns,(c['x']+d,c['y']+d,o) if has else None

def polar(g,p):
    c,z=np.cos(p[4]),np.sin(p[4]); u=p[2]*RO[None,:]*np.cos(PH)[:,None]; v=p[2]*p[3]*RO[None,:]*np.sin(PH)[:,None]; X=p[0]+u*c-v*z; Y=p[1]+u*z+v*c; V=map_coordinates(g,[Y,X],order=1,mode='nearest'); W=np.concatenate([V[-6:],V,V[:6]]); W=cv2.GaussianBlur(W.astype('f4'),(1,0),sigmaX=.01,sigmaY=1.2) if False else W; k=np.exp(-.5*(np.arange(-3,4)/1.2)**2); k/=k.sum(); W=np.apply_along_axis(lambda q:np.convolve(q,k,'same'),0,W)[6:-6]; return W,X,Y

def ridge(V,ns,lo=.70,hi=1.38,wid=.24):
    """for each direction the most prominent crest near the ellipse"""
    out_=[]; nr=len(RO)
    cl=np.minimum.accumulate(V,1); cr_=np.minimum.accumulate(V[:,::-1],1)[:,::-1]
    pr=V-np.maximum(cl,cr_); mx=np.zeros_like(V,bool); mx[:,1:-1]=(V[:,1:-1]>=V[:,:-2])&(V[:,1:-1]>V[:,2:]); ok=mx&(RO>=lo)&(RO<=hi); sc=np.where(ok,pr,0)
    return sc

def refit(i,p0,nit=8,lo=.70,hi=1.38,wid=.22,full=False):
    p=list(p0); g,d,ns=visimg(i,p[2]); p[0]+=d; p[1]+=d; hist=[]
    for it in range(nit):
        V,X,Y=polar(g,p); sc=ridge(V,ns,lo,hi); w0=wid*(1.25 if it<2 else 1.); sw=np.minimum(sc,4*max(np.median(sc.max(1)[sc.max(1)>0]) if (sc.max(1)>0).any() else 1,1e-9))*np.exp(-.5*((RO-1)/w0)**2); j=sw.argmax(1); P_=sc[np.arange(72),j]; good=P_>2.5*ns
        if good.sum()<18: return None
        cap=np.percentile(P_[good],50); w=np.minimum(P_[good],cap)/cap; x=X[np.arange(72),j][good]; y=Y[np.arange(72),j][good]
        a0,q0=p[2],p[3]
        def res(t):
            c,z=np.cos(t[4]),np.sin(t[4]); dx,dy=x-t[0]*a0,y-t[1]*a0; A_=t[2]*a0; u=(dx*c+dy*z)/A_; v=(-dx*z+dy*c)/(A_*t[3]); r=np.hypot(u,v); return np.concatenate([np.sqrt(w)*(r-1)*A_/a0*(1+t[3])/2,[.25*max(0,.32-t[3])*10,.1*max(0,t[3]-1)*50]])
        f=least_squares(res,[p[0]/a0,p[1]/a0,1.,min(q0,.98),p[4]],loss='soft_l1',f_scale=.05,max_nfev=60); t=f.x; q=[t[0]*a0,t[1]*a0,t[2]*a0,t[3],t[4]]
        if q[3]>1: q=[q[0],q[1],q[2]*q[3],1/q[3],q[4]+np.pi/2]
        if not(.4*p0[2]<q[2]<2.2*p0[2]) or q[3]<.2: return None
        dp=np.hypot(q[0]-p[0],q[1]-p[1])/p[2]+abs(q[2]/p[2]-1); p=q; hist.append(dp)
        if it>2 and dp<.004: break
    V,X,Y=polar(g,p); sc=ridge(V,ns,.8,1.22); P_=sc.max(1); j=sc.argmax(1); good=P_>2.5*ns; rms=float(np.sqrt(np.mean((RO[j][good]-1)**2))) if good.any() else np.nan
    p=[p[0]-d,p[1]-d,p[2],p[3],p[4]%np.pi]; return dict(p=p,cov=float(good.mean()),rms=rms,n=it+1,prom=float(np.median(P_)/ns))

def refit2(i,p0,nit=9,lo=.72,hi=1.32,wid=.20):
    p=list(p0); g,d,ns,co=visimg2(i,p[2]); p[0]+=d; p[1]+=d
    for it in range(nit):
        V,X,Y=polar(g,p); sc=ridge(V,ns,lo,hi)
        if co is not None and co[2]>=.25: sc=np.where(np.hypot(X-co[0],Y-co[1])<max(4.5,.42*p0[2]),0,sc)
        w0=wid*(1.25 if it<2 else 1.); top=sc.max(1); sw=np.minimum(sc,4*max(np.median(top[top>0]) if (top>0).any() else 1,1e-9))*np.exp(-.5*((RO-1)/w0)**2); j=sw.argmax(1); P_=sc[np.arange(72),j]; good=P_>2.5*ns
        if good.sum()<20: return None
        cap=np.percentile(P_[good],50); w=np.minimum(P_[good],cap)/cap; x=X[np.arange(72),j][good]; y=Y[np.arange(72),j][good]; a0,q0=p[2],p[3]
        def res(t):
            c,z=np.cos(t[4]),np.sin(t[4]); dx,dy=x-t[0]*a0,y-t[1]*a0; A_=t[2]*a0; r=np.hypot((dx*c+dy*z)/A_,(-dx*z+dy*c)/(A_*t[3])); return np.concatenate([np.sqrt(w)*(r-1)*A_/a0*(1+t[3])/2,[.25*max(0,.32-t[3])*10,.1*max(0,t[3]-1)*50, .35*(t[2]*a0/p0[2]-1), .35*(t[0]*a0-p0[0]-d)/p0[2], .35*(t[1]*a0-p0[1]-d)/p0[2]]])
        f=least_squares(res,[p[0]/a0,p[1]/a0,1.,min(q0,.98),p[4]],loss='soft_l1',f_scale=.05,max_nfev=60); t=f.x; q=[t[0]*a0,t[1]*a0,t[2]*a0,t[3],t[4]]
        if q[3]>1: q=[q[0],q[1],q[2]*q[3],1/q[3],q[4]+np.pi/2]
        if not(.5*p0[2]<q[2]<1.9*p0[2]) or q[3]<.2: return None
        dp=np.hypot(q[0]-p[0],q[1]-p[1])/p[2]+abs(q[2]/p[2]-1); p=q
        if it>2 and dp<.004: break
    return dict(p=[p[0]-d,p[1]-d,p[2],p[3],p[4]%np.pi],n=it+1,used=float(good.mean()))

def cov2(i,p,tol=.09):
    g,d,ns,co=visimg2(i,p[2]); q=list(p); q[0]+=d; q[1]+=d; V,X,Y=polar(g,q); sc=ridge(V,ns,1-tol,1+tol); u=np.ones(72,bool) if co is None or co[2]<.25 else (np.hypot(X-co[0],Y-co[1]).min(1)>=max(4.5,.42*p[2])); return float((sc.max(1)>2.5*ns)[u].mean()) if u.any() else np.nan

def core2(i,p):
    """brightest compact near-infrared peak within 1.3 of the ring ellipse against the ring itself (its median and its 90th percentile, with the 60 degrees around the peak left out)"""
    s=SA[i]; f=None
    for f in('NIR-H','NIR-J','NIR-Y','VIS'):
        a=s['b'][f]
        if a is not None and (a!=0).mean()>.6: break
    a=np.nan_to_num(a.astype('f4')); e=np.concatenate([a[:8].ravel(),a[-8:].ravel(),a[:,:8].ravel(),a[:,-8:].ravel()]); e=e[e!=0]; bg=np.percentile(e,35); g=cv2.GaussianBlur(a-bg,(0,0),1.6); n=g.shape[0]; yy,xx=np.mgrid[:n,:n]; dx,dy=xx-p[0],yy-p[1]; c,z=np.cos(p[4]),np.sin(p[4]); u=(dx*c+dy*z)/p[2]; v=(-dx*z+dy*c)/(p[2]*p[3]); r=np.hypot(u,v); th=np.arctan2(v,u)
    mx=(cv2.dilate(g,np.ones((5,5)))==g)&(r<1.3)
    if not mx.any(): return dict(band=f,ratio=0.,r90=0.,off=np.nan,x=np.nan,y=np.nan,flux=0.,ring=np.nan)
    ys,xs=np.nonzero(mx); k=np.argmax(g[ys,xs]); y0,x0=ys[k],xs[k]; t0=th[y0,x0]; dth=np.abs((th-t0+np.pi)%(2*np.pi)-np.pi); rr_=(r>.88)&(r<1.12)&((dth>np.pi/3)|(r[y0,x0]<.45)); w=g[rr_]; med=np.median(w); p90=np.percentile(w,90); sd=1.4826*np.median(np.abs(np.diff(a[:12],axis=0)))/np.sqrt(2)/(2*np.sqrt(np.pi)*1.6)
    return dict(band=f,ratio=float(g[y0,x0]/max(med,sd)),r90=float(g[y0,x0]/max(p90,sd)),off=float(r[y0,x0]),x=float(x0),y=float(y0),flux=float(g[y0,x0]),ring=float(med),snr=float(med/sd))

def colors(i):
    s=SA[i]; p=RG[i]['p']; rk=RG[i]['m']['ridge']; c=C2[i]; H=s['b']['NIR-H']; V=s['b']['VIS']
    if H is None or (H!=0).mean()<.6 or not np.isfinite(c['x']): return {}
    def sub(a): 
        a=np.nan_to_num(a.astype('f4')); e=np.concatenate([a[:8].ravel(),a[-8:].ravel(),a[:,:8].ravel(),a[:,-8:].ravel()]); e=e[e!=0]; return a-np.percentile(e,40)
    v=cv2.GaussianBlur(sub(V),(0,0),2.0); h=sub(H); n=v.shape[0]; yy,xx=np.mgrid[:n,:n]; dx,dy=xx-p[0],yy-p[1]; cc,z=np.cos(p[4]),np.sin(p[4]); u=(dx*cc+dy*z)/(p[2]*rk); w=(-dx*z+dy*cc)/(p[2]*p[3]*rk); r=np.hypot(u,w); th=np.arctan2(w,u); t0=np.arctan2((-(c['x']-p[0])*z+(c['y']-p[1])*cc)/p[3],(c['x']-p[0])*cc+(c['y']-p[1])*z); dt=np.abs((th-t0+np.pi)%(2*np.pi)-np.pi)
    far=np.hypot(xx-c['x'],yy-c['y'])>7; rm=(r>.82)&(r<1.18)&far&((dt>np.pi/3)|(c['off']<.45)); cm=np.hypot(xx-c['x'],yy-c['y'])<=4
    d=(h[1:]-h[:-1]).ravel(); sdh=1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(2)*2.5  # noise is correlated between pixels
    fv,fh=v[rm].sum(),h[rm].sum(); gv,gh=v[cm].sum(),h[cm].sum(); eh=sdh*np.sqrt(max(rm.sum(),1)); q=lambda a,b:-2.5*np.log10(a/b) if a>0 and b>0 else np.nan
    return dict(ring_col=q(fv,fh),ring_snr=float(fh/eh),core_col=q(gv,gh),npix=int(rm.sum()),upper=bool(fh<3*eh),ring_col_lim=q(fv,max(fh,0)+3*eh) if fv>0 else np.nan)

def even(i):
    """light of the faintest fifth of the ring against its brightest fifth, the 60 degrees around the brightest spot left out"""
    g,ns=ringfit.prep(SA[i]['b']['VIS']); p=list(RG[i]['p']); rk=RG[i]['m']['ridge']; P=np.array([ringfit.samp(g,*ringfit.ell(*p,r*rk)) for r in np.arange(.88,1.13,.04)]); R=P.max(0); c=C2[i]
    if np.isfinite(c['x']) and c['off']>.45:
        cc,z=np.cos(p[4]),np.sin(p[4]); u=((c['x']-p[0])*cc+(c['y']-p[1])*z)/p[2]; v=(-(c['x']-p[0])*z+(c['y']-p[1])*cc)/(p[2]*p[3]); th=np.arctan2(v,u); T=ringfit.TH; d=np.abs((T-th+np.pi)%(2*np.pi)-np.pi); R=R[d>np.pi/6]
    return float(np.percentile(R,20)/max(np.percentile(R,80),ns))

def closure(i):
    """share of 60 directions in which the ring stands above a straight line drawn from the light at 0.7 to the light at 1.35 ring radii, and above the outside, by 2 noise units"""
    g,ns=ringfit.prep(SA[i]['b']['VIS']); p=list(RG[i]['p']); rk=RG[i]['m']['ridge']; rr=np.arange(.5,1.6,.03); P=np.array([ringfit.samp(g,*ringfit.ell(*p,r*rk)) for r in rr]); mid=(rr>.84)&(rr<1.17); k=P[mid].argmax(0); R=P[mid].max(0); rm=rr[mid][k]; I=P[np.abs(rr-.7).argmin()-1:np.abs(rr-.7).argmin()+2].mean(0); O=P[np.abs(rr-1.35).argmin()-1:np.abs(rr-1.35).argmin()+2].mean(0); base=I+(O-I)*(rm-.7)/.65; e=R-base; ok=(e>2.5*ns)&(R>O+2.5*ns); return float(ok.mean()),float(np.median(e)/ns),float(np.median(e/np.maximum(R,ns)))

def kp(z):
    k=round(float(z),2)
    if k not in KP: KP[k]=kpc_per_arcsec(max(k,.005))
    return KP[k]

def kpc_per_arcsec(z,H0=67.7,Om=.31):
    x=np.linspace(0,z,200); E_=np.sqrt(Om*(1+x)**3+1-Om); dc=299792.458/H0*np.trapezoid(1/E_,x); return dc/(1+z)*1000*np.pi/180/3600

def skypos(i,x,y):
    s=SA[i]; h=s['h']; cx=h+(s['x']-round(s['x'])); cy=(h-1)-(s['y']-round(s['y'])); de=ei['dec'][i]+(cy-y)*.1/3600; return ei['ra'][i]-(x-cx)*.1/3600/np.cos(np.radians(ei['dec'][i])),de

def pix(i,ra,de):
    s=SA[i]; h=s['h']; cx=h+(s['x']-round(s['x'])); cy=(h-1)-(s['y']-round(s['y'])); return cx-((ra-float(ei['ra'][i])+180)%360-180)*np.cos(np.radians(float(ei['dec'][i])))*36000, cy-(de-float(ei['dec'][i]))*36000

def eucl(ra,de):
    """EUCL JHHMMSS.ss+DDMMSS.s, cut and not rounded, as the IAU asks"""
    h=ra/15; a=int(h); m=int((h-a)*60); s=((h-a)*60-m)*60; g='-' if de<0 else '+'; d=abs(de); b=int(d); n=int((d-b)*60); t=((d-b)*60-n)*60; return f"EUCL J{a:02d}{m:02d}{int(s*100)/100:05.2f}{g}{b:02d}{n:02d}{int(t*10)/10:04.1f}"

def ellr2(i,x,y):
    p=RGn[i]['p']; c,z=np.cos(p[4]),np.sin(p[4]); dx,dy=x-p[0],y-p[1]; return float(np.hypot((dx*c+dy*z)/p[2],(-dx*z+dy*c)/(p[2]*p[3])))

def entries(i,rad,own):
    E=EV.get(i)
    if E is None or not len(E) or 'object_id' not in E.columns: return []
    f0=E[E.object_id==own].flux_vis_unif; f0=float(f0.iloc[0]) if len(f0) else np.nan; e=E[E.sep<rad]; return [(int(q.object_id),*pix(i,float(q.ra_from_object_id),float(q.dec_from_object_id)),float(q.flux_vis_unif)/f0,float(q.phz_median),int(q.phz_classification)) for q in e.itertuples()]

def best2(i,own):
    a=RGn[i]['p'][2]; L_=[(oid,x,y,fr,z,c,ellr2(i,x,y)) for oid,x,y,fr,z,c in entries(i,max(9,.35*a),own)]
    if not L_: return None,None
    me=[l for l in L_ if l[0]==own]; pool=[]
    if kindn[i][0]!='no clear core': cx,cy=C2n[i]['x'],C2n[i]['y']; pool=[l for l in L_ if np.hypot(l[1]-cx,l[2]-cy)<max(7,.4*a)]
    if not pool: pool=[l for l in L_ if l[6]<1.35]
    return (max(pool,key=lambda l:l[3] if l[3]==l[3] else -1) if pool else None),(me[0] if me else None)

def selfrow(E,oid):
    me=E[E.object_id==oid] if len(E) else E
    if not len(me) and len(E): me=E[E.sep<2.5].sort_values('flux_vis_unif',ascending=False).head(1)
    return me.iloc[0] if len(me) else None

def counts(E,ra,dec,z,f,oid,tmin,dz=.06,fr=.1):
    s=np.hypot(((E.ra_from_object_id-ra+180)%360-180)*np.cos(np.radians(dec)),E.dec_from_object_id-dec)*3600; k=kp(z); m=(E.object_id!=oid)&(E.phz_classification==2)&(s>tmin)&(s*k<200)&(E.flux_vis_unif>fr*f)&((E.phz_median-z).abs()<dz*(1+z)); return np.sort((s[m]*k).values)

def field(E,z,f,th,tmin,seed,n=12):
    C_=E[(E.phz_classification==2)&(E.sep>60)&(E.sep<360-th)&((-2.5*np.log10(E.flux_vis_unif/f)).abs()<.4)&((E.phz_median-z).abs()<.06*(1+z))]
    if len(C_)<3: return None
    C_=C_.sample(min(len(C_),n),random_state=seed); return [counts(E,c.ra_from_object_id,c.dec_from_object_id,float(c.phz_median),float(c.flux_vis_unif),c.object_id,tmin) for c in C_.itertuples()]

def study2(items,getE,who):
    H=[];HF=[];J=[]
    for i,tminr in items:
        E=getE(i)
        if E is None or not len(E) or 'object_id' not in E.columns: continue
        oid,ra,de=who(i); me=selfrow(E,oid)
        if me is None: continue
        z=float(me.phz_median); f=float(me.flux_vis_unif)
        if not(.05<z<1.2) or not f>0 or 200/kp(z)>150: continue
        r=counts(E,ra,de,z,f,int(me.object_id),tminr); F=field(E,z,f,200/kp(z),tminr,1)
        if F is None: continue
        H.append(np.histogram(r,edges)[0]); HF.append(np.mean([np.histogram(c,edges)[0] for c in F],0)); J.append(dict(i=i,z=z,f=f,**{f'r{q}':int((r<q).any()) for q in(30,50,100)},**{f'c{q}':np.mean([(c<q).any() for c in F]) for q in(30,50,100)}))
    return np.array(H),np.array(HF),pd.DataFrame(J)

def eurgb2(s,out=360,Q=8.,k=4.,div=22.,sat=1.25,cs=1.5,lum=.96,black=.4,crop=None,wL=(1.,.25,.2,.2),shift=(0,0),PK=None):
    """color picture: brightness mostly from the sharp visible band, color from H (red), Y+J (green) and VIS (blue); north up, east left; bands without data are left out"""
    B={}; h=s['h']; dx,dy=shift
    for f in BD:
        a=s['b'][f]
        if a is None: B[f]=None; continue
        a=np.nan_to_num(a.astype('f4')); ok=a!=0
        if ok.mean()<.6: B[f]=None; continue
        e=np.concatenate([a[:8].ravel(),a[-8:].ravel(),a[:,:8].ravel(),a[:,-8:].ravel()]); e=e[e!=0]; m=np.percentile(e,30) if e.size else 0.
        d=(a[1:]-a[:-1]).ravel(); d=d[d!=0]; sd=1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(2) if d.size else 1.; a=np.where(ok,a-m,0)*WB[f]
        if crop: c0=int(crop); a=a[h-c0+dy:h+c0+dy,h-c0+dx:h+c0+dx]
        B[f]=(a,sd*WB[f])
    r=lambda X:cv2.resize(X,(out,out),interpolation=cv2.INTER_AREA if X.shape[0]>out else cv2.INTER_CUBIC)
    # a near-infrared pixel far brighter than the visible one next to it is a spoiled pixel: hold it down
    V=B['VIS'][0]; Vd=cv2.dilate(cv2.GaussianBlur(V,(0,0),1.5),np.ones((7,7)))
    for f in BD[1:]:
        if B[f] is not None: B[f]=(np.minimum(B[f][0],12*np.maximum(Vd,0)+12*B[f][1]),B[f][1])
    use=[(w,f) for w,f in zip(wL,BD) if B[f] is not None]; t=sum(w for w,_ in use); Lm=sum(w/t*B[f][0] for w,f in use); n=np.sqrt(sum((w/t*B[f][1])**2 for w,f in use)); Lm=r(Lm)-black*n
    J=[B[f] for f in ('NIR-Y','NIR-J') if B[f] is not None]; Gb=(sum(x[0] for x in J)/len(J),np.sqrt(sum(x[1]**2 for x in J))/len(J)) if J else None; Rb=B['NIR-H']; Bb=B['VIS']
    if Rb is None and Gb is None: H=None
    else:
        if Rb is None: Rb=Gb
        if Gb is None: Gb=((Rb[0]+Bb[0])/2,np.hypot(Rb[1],Bb[1])/2)
        H=np.stack([r(cv2.GaussianBlur(x_[0],(0,0),cs)) for x_ in (Rb,Gb,Bb)],-1); ns=np.sqrt(np.mean([x_[1]**2 for x_ in (Rb,Gb,Bb)]))/(3.*cs); H[...,1]=.72*H[...,1]+.14*(H[...,0]+H[...,2]); Hm=H.mean(-1); w=np.clip((Hm-2*ns)/(8*ns),0,1)[...,None]; q=np.clip(H/np.maximum(Hm,2*ns)[...,None],0,2.6); q=1+(q-1)*sat*w
    c=out//2; g=max(4,out//10); pk=np.percentile(Lm[c-g:c+g,c-g:c+g],98); pk=PK(Lm,n) if PK else pk; st=max(k*n,pk/div); v=np.arcsinh(Q*np.maximum(Lm,0)/st)/np.arcsinh(Q*max(pk,k*n)/st); X=(v[...,None]*(q if H is not None else 1.)*np.ones(3))*lum+.02; mx=X.max(-1,keepdims=True); X=np.where(mx>1,X/mx+(1-1/mx)*.3,X); return (np.clip(X,0,1)*255).astype('u1')

def corner(i,r):
    p=RG[i]['p']; h=SA[i]['h']; r=min(r,h); return float(np.clip(p[0]-r,0,2*h-2*r)),float(np.clip(p[1]-r,0,2*h-2*r)),r

def ringpic(i,px=300,k=2.7,minhalf=26,gray=False,boost=2.1,Q=3.,div=7.,black=1.,**kw):
    """color picture around a ring; the scale is set so that the ring itself, and not the core, is shown at about the same brightness in every picture"""
    s=SA[i]; h=s['h']; p=RG[i]['p']; rk=RG[i]['m']['ridge']; r=min(max(minhalf,k*p[2]*rk),h*1.); N=min(int(round(px*h/r)),2600); f=N/(2*h)
    def PK(L,n):
        x,y=ringfit.ell(*p,rk); v=L[np.clip((y*f).astype(int),0,N-1),np.clip((x*f).astype(int),0,N-1)]; return max(boost*float(np.percentile(v,65)),6*n)
    t=s if not gray else dict(tile=s['tile'],x=s['x'],y=s['y'],h=s['h'],b={q:(s['b'][q] if q=='VIS' else None) for q in BD}); im=eurgb2(t,out=N,Q=Q,div=div,black=black,PK=PK,**kw)
    x0,y0=(p[0]-r)*f,(p[1]-r)*f; w=int(round(2*r*f)); x0=int(round(np.clip(x0,0,N-w))); y0=int(round(np.clip(y0,0,N-w))); c=im[y0:y0+w,x0:x0+w]; return Image.fromarray(c).resize((px,px),Image.LANCZOS if w>px else Image.BICUBIC),2*r*.1

def withbig(fn):
    def f(i,*a,**k):
        if i not in SB: return fn(i,*a,**k)
        s0,g0=SA[i],RG[i]; d=SB[i]['h']-s0['h']; p0=g0['p']
        try:
            SA[i]=SB[i]; RG[i]=dict(g0,p=[p0[0]+d,p0[1]+d,*p0[2:]]); return fn(i,*a,**k)
        finally: SA[i]=s0; RG[i]=g0
    return f

rp = withbig(ringpic)

@withbig
def lin2(i,out=300,r_=2.7,sm=.9,q50=45,up=1.9,floor=.35,gam=.9):
    """visible light on a straight scale: black a little above the sky or at a part of the light in the hole, white at about twice the typical light of the ring"""
    s=SA[i]; a=np.nan_to_num(s['b']['VIS'].astype('f4')); g=cv2.GaussianBlur(a,(0,0),sm); p=RG[i]['p']; rk=RG[i]['m']['ridge']; r=r_*p[2]*rk; r=max(r,8); h=s['h']
    q_=s.get('pad',0); e=edgev(g[q_:g.shape[0]-q_,q_:g.shape[1]-q_]); m=np.percentile(e,40); ns=1.4826*np.median(np.abs(e-np.median(e)))
    ring=np.concatenate([ringfit.samp(g,*ringfit.ell(*p,z*rk)) for z in (.96,1.,1.04)])-m; hole=np.concatenate([ringfit.samp(g,*ringfit.ell(*p,z*rk)) for z in (.45,.6,.7)])-m
    R=max(np.percentile(ring,q50),3*ns); lo=max(floor*min(np.percentile(hole,15),R),0.); hi=lo+up*max(R-lo,3*ns)
    M_=np.float32([[out/(2*r),0,-(p[0]-r)*out/(2*r)],[0,out/(2*r),-(p[1]-r)*out/(2*r)]]); f=out/(2*r); v=cv2.warpAffine(cv2.GaussianBlur(g,(0,0),max(.01,.45/f)) if f<.8 else g,M_,(out,out),flags=cv2.INTER_CUBIC,borderMode=cv2.BORDER_REPLICATE)
    return np.clip((v-m-lo)/(hi-lo),0,1)**gam

def linpic2(i,px=300,k=2.7,gray=False,**kw):
    im,w=rp(i,px,k=k,gray=gray); r_=w/.2/(RG[i]['p'][2]*RG[i]['m']['ridge']); c=np.asarray(im,'f4')/255; L=c.max(2,keepdims=True); col=np.where(L>.02,c/np.maximum(L,.02),1.); col=cv2.GaussianBlur(col.astype('f4'),(0,0),1.0); q_=lin2(i,px,r_,**kw)
    return Image.fromarray((np.clip(col*q_[...,None],0,1)*255).astype('u1')),w
