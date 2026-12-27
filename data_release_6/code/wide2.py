"""Working pictures and light of wide faint sources: the 20 arcsecond map, the light left after unrelated compact sources are cut out, and visible light with its outline. Offsets in arcminutes, north up, east left."""
import os,sys,json,io,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, rlib, gridpic, look; from astropy.wcs import WCS; from scipy import ndimage as nd; from scipy.spatial import ConvexHull; from scipy.spatial.distance import pdist
from concurrent.futures import ProcessPoolExecutor
def resamp(a,h,ra,dec,size,px):
    n=int(size*60/px)//2*2+1; X,Y,A,D=gridpic.radec(ra,dec,n,px); w=WCS(h).celestial; x,y=w.all_world2pix(A,D,0); f=nd.map_coordinates(np.nan_to_num(a),[y,x],order=1,cval=0); return f,X*60,Y*60,A,D
def rob(a): m=np.nanmedian(a); return m,1.4826*np.nanmedian(np.abs(a-m))
def boxmed(a,box,step):
    ny,nx=a.shape; ys=np.arange(step//2,ny,step); xs=np.arange(step//2,nx,step); r=box//2; m=np.array([[np.median(a[max(0,y-r):y+r+1,max(0,x-r):x+r+1]) for x in xs] for y in ys]); yy,xx=np.mgrid[0:ny,0:nx]; return nd.map_coordinates(m,[(yy-step/2)/step,(xx-step/2)/step],order=1,mode='nearest')
def cut(ra,dec,size,which):
    for k in range(4):
        try: return rlib.cutout(ra,dec,size,which)
        except Exception as e: err=e
    raise err
def islands(H,hh,own=(),nsig=5.):
    """compact light of the sharp map: islands above nsig over a wide median, down to 2 sigma; those at the points in own are kept with the source"""
    ph=abs(hh['CDELT2'])*3600; H=np.nan_to_num(H); R=H-boxmed(H,int(60/ph),int(60/ph/3)); s=max(rob(R)[1],.03); lab,n=nd.label(R>2.*s); keep=np.unique(lab[R>nsig*s]); keep=keep[keep>0]; w=WCS(hh).celestial; o=set()
    for r,d in own:
        x,y=[int(round(float(q))) for q in w.all_world2pix(r,d,0)]; o|=set(int(i) for i in np.unique(lab[max(0,y-6):y+7,max(0,x-6):x+7]) if i in keep)
    return R,lab,[int(i) for i in keep],o,s,ph
def nconv(a,mask,fw):
    s=fw/2.3548; n=nd.gaussian_filter(np.where(mask,0,a),s); d=nd.gaussian_filter((~mask).astype(float),s); return np.where(d>.05,n/np.maximum(d,1e-6),0)
def wide(ra,dec,R,own=(),keepall=False,fwhm=60.,nsig=3.,seeds=(),px=5.,ex=None):
    """R: arcminutes. ex: circles around unrelated sources; if None all compact islands of the sharp map are cut out except those at own"""
    size=2*(R+7); L,hl=cut(ra,dec,size*1.05,'dr3-low'); l,X,Y,A,D=resamp(L*1e3,hl,ra,dec,size,px); m0,sg=rob(l); r=np.hypot(X,Y)
    if ex is None:
        H,hh=cut(ra,dec,size*1.05,'dr3'); H=H*1e3; Q,lab,keep,o,s,ph=islands(H,hh,own); m=nd.binary_dilation(np.isin(lab,[i for i in keep if i not in o]),iterations=2); b=hh['BMAJ']*3600; C=nd.gaussian_filter(np.where(m,Q,0),np.sqrt(400.-b*b)/2.3548/ph)*(400./(b*b)); mask=nd.binary_dilation(resamp(C,hh,ra,dec,size,px)[0]>1.5*sg,iterations=1)
    else:
        mask=np.zeros(l.shape,bool)
        for e in ex: x,y=gridpic.xy(ra,dec,e[0],e[1]); mask|=np.hypot(X-float(x)*60,Y-float(y)*60)<e[2]
    zero=m0; fp=np.zeros(l.shape,bool)
    for it in range(5):
        S=nconv(l-zero,mask,fwhm/px); rg=(r>.3*R)&(r<R+6)&~nd.binary_dilation(fp,iterations=int(90/px))&~mask; v=S[rg]
        for _ in range(6): q=np.median(v); z=1.4826*np.median(np.abs(v-q)); v=v[np.abs(v-q)<3*z]
        q,z=v.mean(),v.std(); zero+=q; S=S-q; lb,n=nd.label(S>nsig*z); hit=set()
        for sd in (seeds or [(ra,dec)]): x,y=gridpic.xy(ra,dec,sd[0],sd[1]); hit|=set(np.unique(lb[np.hypot(X-float(x)*60,Y-float(y)*60)<.6]))
        hit.discard(0); fp=np.isin(lb,list(hit))&(r<R)
        if abs(q)<.002 and it: break
    fill=np.where(mask,S,l-zero); beam=1.1331*400.; F=fill[fp].sum()*px*px/beam; pts=np.c_[X[fp],Y[fp]]; las=pdist(pts[ConvexHull(pts).vertices]).max() if len(pts)>5 else 0; w=np.clip(S[fp],0,None); cx,cy=(np.average(X[fp],weights=w),np.average(Y[fp],weights=w)) if len(pts) else (0,0)
    return dict(S144=round(float(F),1),las=round(float(las),2),area=round(float(fp.sum()*px*px/3600),1),cx=round(float(cx),2),cy=round(float(cy),2),noise=round(float(z),3),masked=round(float((mask&fp).sum()/max(fp.sum(),1)),2)),(l-zero,S,z,fp,mask,X,Y)
def meas(t):
    for k in range(2):
        try: return t['n'],wide(t['ra'],t['dec'],t['R'],[tuple(q) for q in t.get('own',())],seeds=[tuple(q) for q in t.get('seeds',())],fwhm=t.get('fwhm',60.),ex=t.get('ex'))[0]
        except Exception as e: err=repr(e)[:200]
    return t['n'],err
def one(t):
    try: return t,wide(t['ra'],t['dec'],t['R'],[tuple(q) for q in t.get('own',())],seeds=[tuple(q) for q in t.get('seeds',())],fwhm=t.get('fwhm',60.),ex=t.get('ex')),look.optical(t['ra'],t['dec'],2*t['R']+2,700)
    except Exception as e: import traceback; return t,traceback.format_exc(),None
def picture(T,path,cell=5.2,procs=6):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    with ProcessPoolExecutor(procs) as exr: G=list(exr.map(one,T))
    fig,ax=plt.subplots(len(T),3,figsize=(3*cell,len(T)*(cell+.15)),squeeze=False); out=[]
    for a,(t,g,o) in zip(ax,G):
        if isinstance(g,str): print(t['n'],g); continue
        m,(l,S,z,fp,mask,X,Y)=g; out.append(dict(n=t['n'],**m)); h=t['R']+1; e=(X[0,0],X[0,-1],Y[0,0],Y[-1,0]); s=rob(l)[1]
        for b in a: b.set_xlim(h,-h); b.set_ylim(-h,h); b.tick_params(labelsize=6)
        e=(-X[0,0] if X[0,0]<0 else X[0,0],)*0 or (X[0,0],X[0,-1],Y[0,0],Y[-1,0]); a[0].imshow(np.arcsinh(nd.gaussian_filter(l,1.2)/s/1.2),origin='lower',cmap='inferno',vmin=-.5,vmax=3.6,extent=e); a[1].imshow(np.arcsinh(S/z/1.5),origin='lower',cmap='inferno',vmin=-.7,vmax=3,extent=e); a[1].contour(X[0],Y[:,0],fp.astype(float),levels=[.5],colors='#35d0ff',linewidths=.8)
        a[0].contour(X[0],Y[:,0],mask.astype(float),levels=[.5],colors='#8dff8d',linewidths=.5)
        if o is not None: a[2].imshow(np.asarray(o[0])[::-1],origin='lower',extent=(h,-h,-h,h)); a[2].contour(X[0],Y[:,0],S/z,levels=[3,6,12],colors='#35d0ff',linewidths=.7); a[2].contour(X[0],Y[:,0],nd.gaussian_filter(l,1.)/s,levels=[5,15,50],colors='#ffd23a',linewidths=.5)
        if t.get('host'): x,y=gridpic.xy(t['ra'],t['dec'],t['host'][0],t['host'][1]); [b.plot(float(x)*60,float(y)*60,'+',c='w',ms=11,mew=1.1) for b in a]
        a[0].set_title(f"{t['n']} {t.get('label','')}  S{m['S144']} {m['las']}' area {m['area']}",fontsize=8,loc='left',pad=2)
        for b in a: b.set_xlim(h,-h); b.set_ylim(-h,h)
    plt.subplots_adjust(.02,.01,.998,.988,.06,.07); fig.savefig(path,dpi=80,pil_kwargs=dict(quality=84)); plt.close(fig); return out
