"""Odd shapes: the LOFAR map beside an optical picture with radio outlines."""
import numpy as np, rlib, look, ned, json, os, pandas as pd; from scipy import ndimage as nd; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from concurrent.futures import ThreadPoolExecutor
rlib.OFFLINE=False; C='.cache/odd'; os.makedirs(C,exist_ok=True)
def radio(ra,dec,size,which='dr3-low'):
    p=f'{C}/{ra:.4f}_{dec:.4f}_{size}_{which}.npy'
    if os.path.exists(p): return np.load(p)
    a,h=rlib.cutout(ra,dec,size,which); a=(a*1e3).astype(np.float32); np.save(p,a); return a
def gals(ra,dec,size):
    p=f'{C}/{ra:.4f}_{dec:.4f}_{size}_ned.parquet'
    if os.path.exists(p): return pd.read_parquet(p)
    d=ned.ned(ra,dec,size/2*1.2)
    if not isinstance(d,pd.DataFrame): return pd.DataFrame(columns=['prefname','prefphytype','ra','dec','z','n_crosref','sep'])
    d=d[d.prefphytype.astype(str).str.startswith(('G','Q'))|d.z.notna()]; d=d[d.z.notna()&(d.z>.003)][['prefname','prefphytype','ra','dec','z','n_crosref','sep']].reset_index(drop=True); d.to_parquet(p); return d
def off(ra0,dec0,ra,dec): return ((np.asarray(ra)-ra0+180)%360-180)*np.cos(np.radians(dec0))*60,(np.asarray(dec)-dec0)*60
def grab(it):
    n,ra,dec,s=it[:4]; return radio(ra,dec,s),radio(ra,dec,s,'dr3'),look.optical(ra,dec,s,420),gals(ra,dec,s)
def draw(axs,it,G=None,labels=True,lev=(3,6,12,24,48,96)):
    n,ra,dec,s=it[:4]; L,H,(O,lay),g=G or grab(it); h=s/2; ex=(h,-h,-h,h); q=np.nanpercentile(L,[16,50]); sg=max(q[1]-q[0],.05); v=np.nan_to_num(L-q[1]); top=np.nanpercentile(v,99.3); a=axs[0]
    a.imshow(np.arcsinh(np.clip(v,-1.5*sg,None)/(2.5*sg)),origin='lower',extent=ex,cmap='inferno',vmin=np.arcsinh(-.5),vmax=np.arcsinh(max(top,8*sg)/(2.5*sg)),interpolation='bilinear')
    b=axs[1]; b.imshow(np.asarray(O)[::-1],origin='lower',extent=ex); m=v.shape[0]; t=np.linspace(h,-h,m); b.contour(t,np.linspace(-h,h,m),nd.gaussian_filter(v,1.),levels=[k*sg for k in lev],colors='#ffb347',linewidths=.6)
    if len(g):
        x,y=off(ra,dec,g.ra,g.dec); k=(np.abs(x)<h)&(np.abs(y)<h); 
        for xx,yy,z,c in zip(x[k],y[k],g.z[k],g.n_crosref[k]):
            b.plot(xx,yy,'o',mfc='none',mec='cyan',ms=5,mew=.6)
            if labels and c>3: b.text(xx-.02*s,yy,f'{z:.3f}',color='cyan',fontsize=5.5,va='center')
    for c in axs: c.set_xticks([]); c.set_yticks([]); c.set_xlim(h,-h); c.set_ylim(-h,h)
    a.set_title(f'{n}  {ra:.3f} {dec:+.3f}  {s} arcmin',fontsize=7,loc='left',pad=2); return sg
def sheet(items,path,cols=3,dpi=100):
    with ThreadPoolExecutor(4) as ex: G=list(ex.map(grab,items))
    rows=-(-len(items)//cols); fig,ax=plt.subplots(rows,cols*2,figsize=(cols*4.1,rows*2.18)); ax=np.atleast_2d(ax)
    for a in ax.ravel(): a.axis('off')
    for i,(it,g) in enumerate(zip(items,G)):
        p=ax[i//cols,2*(i%cols):2*(i%cols)+2]; [q.axis('on') for q in p]; draw(p,it,g)
    plt.subplots_adjust(0.003,.003,.997,.975,.02,.09); fig.savefig(path,dpi=dpi,pil_kwargs=dict(quality=86)); plt.close(fig)
