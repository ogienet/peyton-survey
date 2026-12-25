"""Draws figure 8: the wide glows."""
import sys, os, json; sys.path.insert(0,os.getcwd())
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy import ndimage as nd; from astropy.cosmology import FlatLambdaCDM
import widelobes, widelist, widetest, gridpic, rlib, look
COS=FlatLambdaCDM(70,.3); W={o['no']:o for o in widelist.WIDE}; M={a:q for a,b,q in json.load(open('.cache/wide/measured.json'))}
G_='#7CFC9A'
def host(a,o,ms=8,lab=None,dx=0,dy=0):
    x,y=[float(np.ravel(v)[0])*60 for v in gridpic.xy(o['ra'],o['dec'],np.array([o['home'][1]]),np.array([o['home'][2]]))]; a.plot(x,y,'o',mfc='none',mec=G_,ms=ms,mew=1.1)
    if lab: a.text(x+dx,y+dy,lab,color=G_,fontsize=7,ha='left',va='center')
def bar(a,z,size,kpc=500,col='white'):
    L=kpc/COS.kpc_proper_per_arcmin(z).value; h=size/2; x=h-.07*size; y=-h+.075*size; a.plot([x,x-L],[y,y],color=col,lw=1.6,solid_capstyle='butt'); a.text(x-L/2,y+.025*size,f'{kpc} kpc' if kpc<1000 else f'{kpc/1000:g} Mpc',color=col,fontsize=7,ha='center',va='bottom')
def skybar(a,size,L=10):
    h=size/2; x=h-.07*size; y=-h+.075*size; a.plot([x,x-L],[y,y],color='white',lw=1.6,solid_capstyle='butt'); a.text(x-L/2,y+.025*size,f'{L} arcmin',color='white',fontsize=7,ha='center',va='bottom')
def frame(a,h,step):
    a.set_xlim(h,-h); a.set_ylim(-h,h); t=np.arange(-np.floor(h/step)*step,h+.1,step); a.set_xticks(t); a.set_yticks(t); a.tick_params(labelsize=7)
def main(helpers,panel_letter,out,cache='.cache/paperfig'):
    o=W[30]; m,d=widelobes.measure(o['ra'],o['dec'],o['size'],o['seeds'],z=o['home'][3],join=o['join']); t_,e=widetest.run(o,'GLEAM',ncopy=20); print(t_['flux_mJy'])
    fig=plt.figure(figsize=(7.05,7.95)); gs=fig.add_gridspec(2,1,height_ratios=[3.0,3.75],hspace=.2,left=.075,right=.985,top=.962,bottom=.035); g0=gs[0].subgridspec(1,2,wspace=.17); g9=gs[1].subgridspec(2,1,hspace=.3); a=fig.add_subplot(g0[0]); b=fig.add_subplot(g0[1]); h=30.
    f=d['F']*1e3; ext=(d['x'][0,0],d['x'][0,-1],d['y'][0,0],d['y'][-1,0]); im=a.imshow(f,origin='lower',extent=ext,cmap='inferno',vmin=-.5*d['sg']*1e3*3,vmax=np.nanpercentile(f[d['R']],96),interpolation='bilinear',rasterized=True); a.contour(d['x'],d['y'],d['R'].astype(float),levels=[.5],colors='white',linewidths=.7); host(a,o,9); x0,y0=[float(np.ravel(v)[0])*60 for v in gridpic.xy(o['ra'],o['dec'],np.array([o['home'][1]]),np.array([o['home'][2]]))]; a.annotate('UGC 3911',(x0-1.1,y0+1.1),(-15.5,17.5),color=G_,fontsize=7.5,ha='center',arrowprops=dict(arrowstyle='-',color=G_,lw=.8,shrinkA=1,shrinkB=0)); bar(a,o['home'][3],60)
    a.set_title('LOFAR, 144 MHz, compact sources removed',loc='left'); frame(a,h,20); a.set_xlabel('Arcminutes west to east'.replace('west to east','(east to the left)')); a.set_ylabel('Arcminutes north')
    G=e['Gs']-np.median(e['Gs'][e['ok']]); w=e['ok'].astype(float); N=G.shape[0]; px=45/60.; g=(np.arange(N)-(N-1)/2)*px; s=nd.gaussian_filter(G*w,1.3)/np.maximum(nd.gaussian_filter(w,1.3),.05)*1e3; b.imshow(s,origin='lower',extent=(-g[0],-g[-1],g[0],g[-1]),cmap='inferno',vmin=np.nanpercentile(s,25),vmax=np.nanpercentile(s,99.7),interpolation='bilinear',rasterized=True); b.contour(d['x'],d['y'],d['R'].astype(float),levels=[.5],colors='white',linewidths=.7); host(b,o,9); b.set_title('Murchison Widefield Array, 200 MHz',loc='left'); frame(b,h,20); b.set_xlabel('Arcminutes (east to the left)')
    panel_letter(a,'a',dx=-.13,dy=1.03); panel_letter(b,'b',dx=-.13,dy=1.03); nos=[31,32,33,34,35,36,37]; ax=[]
    for r in range(2):
        g1=g9[r].subgridspec(1,4,wspace=.24)
        for c in range(4): ax.append(fig.add_subplot(g1[c]))
    size={31:32,32:32,33:40,34:20,35:30,36:30,37:26}; step={31:10,32:10,33:15,34:5,35:10,36:10,37:10}
    for q,n,L in zip(ax,nos,'cdefghi'):
        o=W[n]; z=size[n]; v,_h=rlib.cutout(o['ra'],o['dec'],z,'dr3-low'); v=np.nan_to_num(v*1e3); p=np.nanpercentile(v,[16,50]); sg=max(p[1]-p[0],.02); v=nd.gaussian_filter(v-p[1],.8); q.imshow(np.arcsinh(v/sg/1.2),origin='lower',extent=(z/2,-z/2,-z/2,z/2),cmap='inferno',vmin=-.7,vmax=4.4,interpolation='bilinear',rasterized=True); (host(q,o,7),bar(q,o['home'][3],z,500)) if n!=35 else skybar(q,z); frame(q,z/2,step[n]); q.set_title(f'Peyton-R{n}',loc='left'); panel_letter(q,L,dx=-.2,dy=1.05)
    q=ax[7]; O,lay=look.optical(W[30]['home'][1],W[30]['home'][2],3.,420); q.imshow(np.asarray(O)[::-1],origin='lower',extent=(1.5,-1.5,-1.5,1.5),interpolation='bilinear',rasterized=True); q.set_title('UGC 3911, visible light',loc='left'); q.set_xticks([-1,0,1]); q.set_yticks([-1,0,1]); q.tick_params(labelsize=7); panel_letter(q,'j',dx=-.2,dy=1.05); print('optical layer',lay)
    return fig
