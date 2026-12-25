"""Peyton Survey, Data Release 4: the functions that measured, sorted and drew the strange shapes, as they stood in the notebook at the end. They read names that the notebook fills first:
SA, SO: stamps by index and larger stamps by work name (see oddlib.py); T2I: work name -> index in ei; ei: catalog rows (id, ra, dec); F4: outlines by work name; S3: first outlines; MAN: frames set by hand (shift right, shift down, half side, in pixels); BD: the bands; GRAY: shapes shown in visible light only.
WB: weights of the bands in the color pictures."""
import collections, numpy as np, cv2
from scipy import ndimage as ndi
from PIL import Image
import oddlib
BD = ('VIS', 'NIR-Y', 'NIR-J', 'NIR-H')
SH = ('hook', 'loop', 's', 'corner', 'bow', 'fan', 'chain', 'other')   # the words for the shapes
WB = {'VIS': 2.6, 'NIR-Y': 1.22, 'NIR-J': 1.0, 'NIR-H': 0.82}

ST=lambda t: SO.get(t) or SA[T2I[t]]

def clean2(t,st,lo=25.5,hi=22.9):
    s=ST(t); g,ns,ok=oddlib.smooth(s); h=s['h']
    for mu in np.arange(lo,hi,-.25):
        T=max(oddlib.flux(mu),3*ns); B=oddlib.region(g,T)
        if B is None: return None
        D=cv2.dilate(B.astype('u1'),np.ones((5,5)))>0; edge=B[0].any() or B[-1].any() or B[:,0].any() or B[:,-1].any()
        if any(D[int(np.clip(h+y,0,2*h-1)),int(np.clip(h+x,0,2*h-1))] for x,y in st): continue
        if edge and t!='M364': continue
        d,p,q=oddlib.feret(B); return dict(level=23.9-2.5*np.log10(T/oddlib.PIX**2),extent=d*.1,mask=B,area=float(B.sum())*.01,p=p,q=q)
    return None

def light(t):
    """brightness of the whole shape in the visible and in H, and the color of its bright middle and of its faint half"""
    s=ST(t); B=F4[t]['mask'].copy(); h=s['h']; cx,cy,half=frame4(t); yy,xx=np.indices(B.shape); B&=(np.abs(xx-cx)<half*1.05)&(np.abs(yy-cy)<half*1.05); r=dict(npix=int(B.sum()))
    def sub(a,sm): a=np.nan_to_num(np.asarray(a,'f4')); g=cv2.GaussianBlur(a,(0,0),sm) if sm else a; n=max(8,a.shape[0]//25); e=np.concatenate([g[:n].ravel(),g[-n:].ravel(),g[:,:n].ravel(),g[:,-n:].ravel()]); e=e[e!=0]; return g-(np.percentile(e,40) if e.size>50 else 0)
    V0=sub(s['b']['VIS'],0); r['vis']=float(V0[B].sum()); H=s['b']['NIR-H']; ok=H is not None and (np.nan_to_num(H)[B]!=0).mean()>.95 if B.any() else False
    if ok:
        H0=sub(H,0); r['h']=float(H0[B].sum()); v=sub(s['b']['VIS'],2.0); hh=sub(H,1.0); q=hh[B]; hi=B&(hh>np.percentile(q,85)); lo=B&(hh<np.percentile(q,55)); n=H0[~cv2.dilate(B.astype('u1'),np.ones((15,15))).astype(bool)]; n=n[n!=0]; sd=1.4826*np.median(np.abs(n-np.median(n)))*2.2 if n.size else np.nan
        a,b=v[hi].sum(),hh[hi].sum(); c,d=v[lo].sum(),hh[lo].sum(); r['c_in']=float(-2.5*np.log10(a/b)) if a>0 and b>0 else np.nan; r['c_out']=float(-2.5*np.log10(c/d)) if c>0 and d>0 else np.nan; r['snr_out']=float(d/(sd*np.sqrt(max(lo.sum(),1)))) if sd==sd else np.nan
    return r

def light3(t):
    s=ST(t); 
    if t not in F4 or F4[t].get('mask') is None: return None
    B=F4[t]['mask'].copy(); cx,cy,half=frame4(t); yy,xx=np.indices(B.shape); B&=(np.abs(xx-cx)<half*1.05)&(np.abs(yy-cy)<half*1.05); H=s['b']['NIR-H']
    if H is None or not B.any() or (np.nan_to_num(H)[B]!=0).mean()<=.95: return None
    def sub(a,sm): a=np.nan_to_num(np.asarray(a,'f4')); g=cv2.GaussianBlur(a,(0,0),sm) if sm else a; n=max(8,a.shape[0]//25); e=np.concatenate([g[:n].ravel(),g[-n:].ravel(),g[:,:n].ravel(),g[:,-n:].ravel()]); e=e[e!=0]; return g-(np.percentile(e,40) if e.size>50 else 0)
    v=sub(s['b']['VIS'],2.0); hh=sub(H,1.0); o={}
    for k,R_ in (('H',hh),('V',v),('both',v/np.std(v[B])+hh/np.std(hh[B]))):
        q=R_[B]; hi=B&(R_>np.percentile(q,85)); lo=B&(R_<np.percentile(q,55)); a,b=v[hi].sum(),hh[hi].sum(); c,d=v[lo].sum(),hh[lo].sum(); o[k]=(-2.5*np.log10(a/b) if a>0 and b>0 else np.nan)-(-2.5*np.log10(c/d) if c>0 and d>0 else np.nan)
    return o

def frame4(t):
    s=ST(t); h=s['h']
    if t in MAN: dx,dy,half=MAN[t]; return h+dx,h+dy,half
    r=F4[t] if (t in SO or not S3.get(t)) else S3[t]; B=r['mask']; ys,xs=np.where(B); y0,y1,x0,x1=ys.min(),ys.max(),xs.min(),xs.max(); half=min(max(26,.60*max(y1-y0,x1-x0)+4),h); cx=np.clip((x0+x1)/2,half,2*h-half); cy=np.clip((y0+y1)/2,half,2*h-half); return cx,cy,half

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

def oddpic(t,px=150,Q=6.,div=9.,black=1.,boost=1.5,q=80,gray=False,fr=None,**kw):
    s=ST(t); h=s['h']; cx,cy,half=fr or frame4(t); N=min(int(round(px*h/half)),2600); f=N/(2*h); r=F4[t] if (t in SO or not S3.get(t)) else S3[t]; B=r['mask'].copy()
    yy,xx=np.indices(B.shape); B&=(np.abs(xx-cx)<half)&(np.abs(yy-cy)<half)
    def PK(L,n): v=L[cv2.resize(B.astype('u1'),(N,N),interpolation=cv2.INTER_NEAREST)>0]; return max(boost*float(np.percentile(v,q)),8*n) if v.size else 8*n
    u=s if not gray else dict(tile=s['tile'],x=s['x'],y=s['y'],h=h,b={k_:(s['b'][k_] if k_=='VIS' else None) for k_ in BD}); im=eurgb2(u,out=N,Q=Q,div=div,black=black,PK=PK,**kw)
    w=int(round(2*half*f)); x0=int(round(np.clip((cx-half)*f,0,max(N-w,0)))); y0=int(round(np.clip((cy-half)*f,0,max(N-w,0)))); c=im[y0:y0+w,x0:x0+w]
    return Image.fromarray(c).resize((px,px),Image.LANCZOS if w>px else Image.BICUBIC),2*half*.1

def isosub(a,cx,cy,rmax,sm=0.,mask=None):
    """subtract a model with elliptical isophotes: center fixed, axis ratio and angle from the light itself in rings, median along each ellipse"""
    H,W=a.shape; yy,xx=np.indices(a.shape); x=xx-cx; y=yy-cy; g=cv2.GaussianBlur(a,(0,0),1.)
    q,pa=1.,0.
    for it in range(12):
        c,s=np.cos(pa),np.sin(pa); u=x*c+y*s; v=(-x*s+y*c)/q; r=np.hypot(u,v); w=(r<rmax*.45)&(r>2); wt=np.clip(g[w],0,None)*r[w]**.5; X=x[w]; Y=y[w]; sxx=(wt*X*X).sum(); syy=(wt*Y*Y).sum(); sxy=(wt*X*Y).sum(); T=wt.sum(); sxx/=T; syy/=T; sxy/=T
        pa=.5*np.arctan2(2*sxy,sxx-syy); d=np.sqrt((sxx-syy)**2+4*sxy**2); q=np.sqrt(max((sxx+syy-d)/(sxx+syy+d),.2))
    c,s=np.cos(pa),np.sin(pa); u=x*c+y*s; v=(-x*s+y*c)/q; r=np.hypot(u,v)/np.sqrt(1/q)  # circularized
    ed=np.concatenate([np.arange(0,12,1.),12*1.09**np.arange(0,60)]); ed=ed[ed<rmax*1.3]; rc=.5*(ed[1:]+ed[:-1]); m=[]
    ok=np.ones_like(a,bool) if mask is None else ~mask
    for e0,e1 in zip(ed[:-1],ed[1:]):
        z=a[(r>=e0)&(r<e1)&ok]; m.append(np.median(z) if z.size>3 else np.nan)
    m=np.array(m); k=np.isfinite(m); mod=np.interp(r,rc[k],m[k]); return a-mod,mod,q,np.degrees(pa)

def decide(r):
    a,b=r.a,r.b; bad={'normal','ring'}
    if a in bad and b in bad: return ('drop:'+('ring' if a==b=='ring' else 'normal'),'')
    v=collections.Counter()
    for x,x2 in ((a,r.a2),(b,r.b2)):
        if x in SH: v[x]+=1.
        if x2 in SH: v[x2]+=.45
    if r.me in SH: v[r.me]+=.3
    top=v.most_common(2); s=top[0][0]
    if a==b: return (s,'clear')
    if a in bad or b in bad: return (s,'doubtful')
    return (s,'doubtful')

def wilson(k,n,z=1.): p=k/n; d=1+z*z/n; c_=(p+z*z/(2*n))/d; w=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return p,c_-w,c_+w

def kpc_per_arcsec(z,H0=67.7,Om=.31):
    x=np.linspace(0,z,200); E_=np.sqrt(Om*(1+x)**3+1-Om); dc=299792.458/H0*np.trapezoid(1/E_,x); return dc/(1+z)*1000*np.pi/180/3600

def eucl(ra,de):
    """EUCL JHHMMSS.ss+DDMMSS.s, cut and not rounded, as the IAU asks"""
    h=ra/15; a=int(h); m=int((h-a)*60); s=((h-a)*60-m)*60; g='-' if de<0 else '+'; d=abs(de); b=int(d); n=int((d-b)*60); t=((d-b)*60-n)*60; return f"EUCL J{a:02d}{m:02d}{int(s*100)/100:05.2f}{g}{b:02d}{n:02d}{int(t*10)/10:04.1f}"
