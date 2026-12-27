"""Working pictures of large faint features, with a position grid to measure by."""
import numpy as np, coarse, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy import ndimage as nd
def radec(ra,dec,n,px):
    g=(np.arange(n)-(n-1)/2)*px/3600; X,Y=np.meshgrid(-g,g); r=np.radians(X); q=np.radians(Y); a0,d0=np.radians(ra),np.radians(dec); den=np.cos(d0)-q*np.sin(d0)
    A=np.degrees(a0+np.arctan2(r,den)); D=np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den))); return X,Y,A,D
def xy(ra,dec,r,d):
    r0,d0=np.radians(ra),np.radians(dec); r1,d1=np.radians(np.asarray(r,float)),np.radians(np.asarray(d,float)); c=np.sin(d0)*np.sin(d1)+np.cos(d0)*np.cos(d1)*np.cos(r1-r0)
    x=np.degrees(np.cos(d1)*np.sin(r1-r0)/c); y=np.degrees((np.cos(d0)*np.sin(d1)-np.sin(d0)*np.cos(d1)*np.cos(r1-r0))/c); bad=c<.2; return np.where(bad,np.nan,x),np.where(bad,np.nan,y)
def flat(f,frac=5.,cut=(1,97)):
    ok=np.isfinite(f); b=max(6,f.shape[0]/frac); g=np.where(ok,np.clip(f,*np.nanpercentile(f,cut)),0); return f-nd.gaussian_filter(g,b)/np.maximum(nd.gaussian_filter(ok.astype(float),b),.05)
def panel(ax,V,W,ra,dec,size,px,sm,title='',step=(None,None),lohi=(4,99.4),frac=5.,marks=(),gal=None,cmap='inferno',data=None):
    f=coarse.view(V,W,ra,dec,size,px,sm) if data is None else data; f=flat(f,frac); n=f.shape[0]; X,Y,A,D=radec(ra,dec,n,px); q=np.nanpercentile(f,lohi); h=n*px/3600/2
    ax.imshow(f,origin='lower',cmap=cmap,vmin=q[0],vmax=q[1],extent=(h,-h,-h,h),interpolation='bilinear')
    sd=step[1] or (1 if size<9 else 2 if size<18 else 5); sr=step[0] or (sd/max(np.cos(np.radians(dec)),.1)); sr=min([.5,1,2,2.5,5,10,15,20,30],key=lambda k:abs(np.log(k/sr))); A2=(A-ra+180)%360-180
    cs=ax.contour(X[:,::1],Y,A2+ra,levels=np.arange(np.floor((ra-90)/sr)*sr,ra+90,sr),colors='white',linewidths=.35,alpha=.45); ax.clabel(cs,fmt=lambda v:f'{v%360:g}',fontsize=6.5)
    cs=ax.contour(X,Y,D,levels=np.arange(-90,90.1,sd),colors='white',linewidths=.35,alpha=.45); ax.clabel(cs,fmt=lambda v:f'{v:+g}',fontsize=6.5)
    for m in marks:
        x,y=xy(ra,dec,m[0],m[1]); 
        if m[2]: t=np.linspace(0,2*np.pi,90); ax.plot(x+m[2]*np.cos(t),y+m[2]*np.sin(t),color='cyan',lw=.7)
        else: ax.plot(x,y,'c+',ms=5)
        if abs(x)<h and abs(y)<h: ax.text(x,y-(m[2] or .02*size),m[3],color='cyan',fontsize=6.5,ha='center',va='top')
    ax.set_xlim(h,-h); ax.set_ylim(-h,h); ax.set_title(title,fontsize=8,loc='left'); ax.set_xticks([]); ax.set_yticks([])

def clean(f,sm,k=4.):
    """stars leave bright or hollow spots in narrow-band maps: clip them, then smooth"""
    med=nd.median_filter(np.nan_to_num(f),7); s=1.48*np.nanmedian(np.abs(f-med)); bad=~np.isfinite(f)|(np.abs(f-med)>k*s); w=(~bad).astype(float); q=nd.gaussian_filter(w,sm); return np.where(q>.05,nd.gaussian_filter(np.where(bad,0,f),sm)/np.maximum(q,.05),np.nan)
def multi(V,W,fields,surveys,path,px0=None,dpi=80,cell=4.3,smr=1.7,smo=2.2,frac=4.,marks=()):
    import hips
    fig,ax=plt.subplots(len(fields),1+len(surveys),figsize=(cell*(1+len(surveys)),cell*1.04*len(fields)),squeeze=False)
    for i,(name,ra,de,size,step) in enumerate(fields):
        px=max(51.5,size*3600/560); n=int(round(size*3600/px)); X,Y,A,D=radec(ra,de,n,px); panel(ax[i,0],V,W,ra,de,size,px,smr*51.5/px*1.6,f'{name}  LOFAR 144 MHz',step=step,frac=frac,marks=marks); o=3 if px>=45 else 4
        for j,(k,s) in enumerate(surveys.items()):
            f=hips.sample(s,min(o,int(hips.prop(s).get('hips_order',3))),A,D)
            if f.ndim==3: f=f[...,:3].mean(-1)
            f=clean(f.astype(float),smo*75/px)
            if np.isfinite(f).mean()<.05: ax[i,1+j].set_axis_off(); continue
            panel(ax[i,1+j],None,None,ra,de,size,px,1,k,step=step,data=f,cmap='viridis',frac=frac)
    plt.tight_layout(pad=.4); fig.savefig(path,dpi=dpi,pil_kwargs=dict(quality=86)); plt.close(fig)
