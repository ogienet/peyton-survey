"""Figures of the paper: 1 B2 1736+37B and its far lobe, 2 the wide glows, 3 the odd shapes, 4 six finds beside the visible sky, 5 the spectra of the steep clouds with bright parts and dim light apart."""
import os,sys,json; sys.path[:0]=[os.getcwd(),'peyton6']
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy import ndimage as nd
import oddfig, gridpic, shapepics, wide2
import matplotlib.patheffects as pe
PE=[pe.withStroke(linewidth=2.6,foreground='#101010')]
G_='#7CFC9A'; B_='#58c7ff'; O_='#ffb347'; W=7.05
def prepare():
    import pics6; F=json.load(open('.cache/r6/final6.json')); T={t['n']:t for t in pics6.tasks()}; TW={t['n']:t for t in json.load(open('.cache/r5/tasks_wide.json'))}; G=json.load(open('.cache/r6/groups.json')); out=[]
    for f in F:
        n=f['n']; w=f['kind']=='wide radio glow'; t=TW[n] if w else T[n]; size=min(2*(t['R']+4)+2,1.42*f['size']) if w else T[n]['size']; homes=[f['home']] if f['home'] else []
        if n==25: homes=[[52.55313,8.58471],[52.57347,8.64833]]
        if n==360: homes=[[278.99389,51.45894],[279.08582,51.46648]]
        if n==161: homes=[[156.545764,19.46707],[156.55647,19.44183]]
        if n==111: homes=[]
        out.append(dict(no=f['no'][7:],n=n,kind='wide' if w else 'shape',ra=t['ra'],dec=t['dec'],size=round(size,1),homes=homes,z=f['z'],ztext='z = '+(f"{f['z']:.3f}" if f['z'] else '0.092 (group)' if n==361 else '?'),group=[g[:3] for g in (G.get(str(n)) or {}).get('members',[])] if n!=269 else json.load(open('.cache/r6/group269.json'))))
    json.dump(out,open('.cache/r6/finds6.json','w')); return out
def finds(): return json.load(open('.cache/r6/finds6.json'))
def xy(ra0,dec0,ra,dec): x,y=gridpic.xy(ra0,dec0,np.atleast_1d(np.asarray(ra,float)),np.atleast_1d(np.asarray(dec,float))); return np.ravel(x)*60,np.ravel(y)*60
def bar(a,s,fs=7,x0=None,y0=None,c='w'):
    b=next(b for b in (10,5,2,1) if b<=s/3.2); h=s/2; x=h-.07*s if x0 is None else x0; y=-h+.07*s if y0 is None else y0; a.plot([x,x-b],[y,y],color=c,lw=1.4,solid_capstyle='butt',path_effects=PE); a.text(x-b/2,y+.025*s,f"{b}\u2032",color=c,fontsize=fs,ha='center',va='bottom',path_effects=PE)
def clean(a,s): h=s/2; a.set_xlim(h,-h); a.set_ylim(-h,h); a.set_xticks([]); a.set_yticks([]); a.set_aspect('equal')
def sky(a,ra,dec,s,k=1.1): h=s/2; O,lay=shapepics.sky(ra,dec,s); a.imshow(np.clip(np.asarray(O).astype(float)*k,0,255).astype(np.uint8)[::-1],origin='lower',extent=(h,-h,-h,h),interpolation='bilinear',rasterized=True); return lay
def arr(n): d=np.load(f'.cache/r6/wide_arr/{n}_4.0.npz'); return d['X'],d['Y'],d['S']/float(d['z']),d['fp']
def fig1(letter):
    m=np.load('.cache/r6/b2_maps.npz'); X,Y,v=m['X'],m['Y'],m['S60']/float(m['z60']); ra0,de0=264.587219,37.559399; H=4.74; fig=plt.figure(figsize=(W,H)); a=fig.add_axes([.44/W,.27/H,2.5/W,4.265/H])
    a.pcolormesh(X,Y,np.arcsinh(v/1.4),cmap='inferno',vmin=-.6,vmax=3.3,shading='nearest',rasterized=True); a.contour(X,Y,v,levels=[3],colors='w',linewidths=.6); a.set_xlim(11.9,-11.9); a.set_ylim(-18.2,22.6); a.set_aspect('equal'); a.plot(0,0,'+',c='#1a1a1a',ms=8,mew=1.3); a.set_xticks([10,5,0,-5,-10]); a.set_yticks([-15,-10,-5,0,5,10,15,20]); a.set_ylabel('arcminutes from the core',labelpad=1)
    for t,x,y in (('inner double',-2.6,2.6),('far lobe',-3.1,-11.),('northern patch',-3.2,18.6)): a.text(x,y,t,color='w',fontsize=8,ha='left',va='center')
    k=1000/162.226; a.plot([11.0,11.0-k],[-16.9,-16.9],c='w',lw=1.4,solid_capstyle='butt'); a.text(11.0-k/2,-16.5,'1 Mpc',color='w',fontsize=7,ha='center',va='bottom')
    w=1.925; P=[(3.1,4.535-w),(3.1+w+.09,4.535-w),(3.1,.27)]; ax=[fig.add_axes([x/W,y/H,w/W,w/H]) for x,y in P]
    L,h=wide2.cut(ra0,de0+.6/60,11.,'dr3'); q,XX,YY,_,_=wide2.resamp(np.nan_to_num(L)*1e3,h,ra0,de0+.6/60,9.8,1.5); s=wide2.rob(q)[1]; ax[0].pcolormesh(XX[0],YY[:,0],np.arcsinh(q/s/2.2),cmap='inferno',vmin=-.3,vmax=5.2,shading='nearest',rasterized=True); clean(ax[0],9.8); bar(ax[0],9.8); ax[0].set_title('inner double, sharp map',pad=2,loc='left',fontsize=8)
    d=json.load(open('.cache/r6/b2_1736_spec.json')); import re; g=np.array([(float(x[1]),float(x[2]),float(re.search(r'z\s*=\s*([\d.]+)',str(x[3])).group(1))) for x in d if x[1]!='err' and re.search(r'GALAXY.*?z\s*=\s*([\d.]+)',str(x[3]))])
    for b,(cx,cy),nm in ((ax[1],(1.5,-11.),'far lobe'),(ax[2],(.8,18.2),'northern patch')):
        dec=de0+cy/60; ra=ra0+cx/60/np.cos(np.radians(dec)); sky(b,ra,dec,11.5); b.contour(X-cx,Y-cy,v,levels=[3,6,12,24,48],colors=O_,linewidths=.7); clean(b,11.5); bar(b,11.5); b.set_title(nm+', visible light',pad=2,loc='left',fontsize=8)
        for lo,hi,c,mk in ((.1323,.1387,G_,'o'),(.1523,.1601,B_,'s')): e=g[(g[:,2]>lo)&(g[:,2]<hi)]; x,y=xy(ra,dec,e[:,0],e[:,1]); b.plot(x,y,mk,mfc='none',mec=c,ms=6,mew=.9)
    e=fig.add_axes([5.58/W,.6/H,1.42/W,(w-.33)/H]); nu=np.array([144,325,887.5,1400]); S=np.array([173.,66.7,35.6,28.0]); er=np.array([17.3,9.8,3.7,3.5]); e.errorbar(nu,S,er,fmt='o',ms=4,color='#b3541e',capsize=2,lw=1); x=np.array([120,1700.]); e.plot(x,173*(x/144)**-.8,'--',c='#6B6B6B',lw=1); e.set_xscale('log'); e.set_yscale('log'); e.set_xticks([150,400,1000]); e.set_xticklabels(['150','400','1,000']); e.set_yticks([20,50,100,200]); e.set_yticklabels(['20','50','100','200']); e.minorticks_off(); e.set_ylim(17,260); e.set_xlim(115,1800); e.set_xlabel('frequency (MHz)',labelpad=1); e.set_ylabel('light (mJy)',labelpad=3,fontsize=8); e.text(360,125,'slope \u22120.8',fontsize=7,color='#555555'); e.set_title('far lobe, spectrum',pad=2,loc='left',fontsize=8)
    for q_,l,dx,dy in ((a,'a',-.02,1.),(ax[0],'b',-.0,1.),(ax[1],'c',-.0,1.),(ax[2],'d',-.0,1.),(e,'e',-.0,1.)): pass
    a.set_title('a',loc='left',fontweight='bold',pad=2,fontsize=9)
    for q_,l in ((ax[0],'b'),(ax[1],'c'),(ax[2],'d'),(e,'e')): t=q_.get_title(loc='left'); q_.set_title(t,loc='left',pad=2,fontsize=8,x=.1 if q_ is not e else .13); q_.text(0,1,l,transform=q_.transAxes,fontweight='bold',fontsize=9,va='bottom',ha='left')
    return fig
def panels(F,draw,cols=5):
    r=-(-len(F)//cols); fig,ax=plt.subplots(r,cols,figsize=(W,W/cols*r+.19*r),squeeze=False)
    for a in ax.ravel()[len(F):]: a.set_visible(False)
    for a,f in zip(ax.ravel(),F): draw(a,f); clean(a,f['size']); bar(a,f['size']); a.set_title(f['no'],loc='left',pad=2)
    fig.subplots_adjust(.004,.004,.996,.968,.035,.13); return fig
def homes(a,f,ms=7):
    for hr,hd in f['homes']: x,y=xy(f['ra'],f['dec'],hr,hd); a.plot(x,y,'o',mfc='none',mec=G_,ms=ms,mew=.9)
def dwide(a,f): X,Y,v,fp=arr(f['n']); top=np.nanpercentile(v[fp],97); a.pcolormesh(X,Y,np.arcsinh(v/1.5),cmap='inferno',vmin=-.7,vmax=np.arcsinh(max(top,7)/1.5),shading='nearest',rasterized=True); a.contour(X,Y,fp.astype(float),levels=[.5],colors='w',linewidths=.6); homes(a,f)
def dshape(a,f):
    s=f['size']; h=s/2; L=oddfig.radio(f['ra'],f['dec'],s); q=np.nanpercentile(L,[16,50]); sg=max(q[1]-q[0],.05); v=np.nan_to_num(L-q[1]); top=np.nanpercentile(v,99.3); a.imshow(np.arcsinh(np.clip(v,-1.5*sg,None)/(2.5*sg)),origin='lower',extent=(h,-h,-h,h),cmap='inferno',vmin=np.arcsinh(-.5),vmax=np.arcsinh(max(top,8*sg)/(2.5*sg)),interpolation='bilinear',rasterized=True); homes(a,f)
def fig2(): return panels([f for f in finds() if f['kind']=='wide' and f['n']!=288],dwide)
def fig3(): return panels([f for f in finds() if f['kind']!='wide'],dshape)
def fig4(pick=(27,361,161,490,269,306),cols=3):
    F={f['n']:f for f in finds()}; r=-(-len(pick)//cols); fig,ax=plt.subplots(r,cols,figsize=(W,W/cols*r+.22*r),squeeze=False)
    for a,n in zip(ax.ravel(),pick):
        f=F[n]; s=f['size']; h=s/2; sky(a,f['ra'],f['dec'],s)
        if f['kind']=='wide': X,Y,v,fp=arr(n); a.contour(X,Y,v,levels=[3,6,12,24],colors=O_,linewidths=.7)
        else: L=oddfig.radio(f['ra'],f['dec'],s); q=np.nanpercentile(L,[16,50]); sg=max(q[1]-q[0],.05); m=L.shape[0]; a.contour(np.linspace(h,-h,m),np.linspace(-h,h,m),nd.gaussian_filter(np.nan_to_num(L-q[1]),1.),levels=[k*sg for k in (3,6,12,24,48,96)],colors=O_,linewidths=.6)
        for g in f['group']: x,y=xy(f['ra'],f['dec'],g[0],g[1]); a.plot(x,y,'o',mfc='none',mec=G_,ms=5.5,mew=.8)
        for hr,hd in f['homes']: x,y=xy(f['ra'],f['dec'],hr,hd); a.plot(x,y,'s',mfc='none',mec=B_,ms=8,mew=1.1)
        clean(a,s); bar(a,s); a.set_title(f"{f['no']}, {f['ztext']}",loc='left',pad=2)
    fig.subplots_adjust(.004,.004,.996,.955,.03,.12); return fig
NAMES={111:'Abell 1809',173:'2MASX J0720+2117',25:'two galaxies and a band',306:'UGC 10853',360:'CGCG 279-018'}
def fig5():
    import tables6; F={f['n']:f for f in finds()}; fig,ax=plt.subplots(2,3,figsize=(W,3.9),sharex=True,sharey=True); C1,C2='#1f6fb2','#b3541e'; x=np.array([125,1650.])
    for a,(n,nm) in zip(ax.ravel(),NAMES.items()):
        P=tables6.STEEP[n]
        if len(P)==1: a.plot(x,P[0]['S']*(x/144)**-.7,':',c='#8a8a8a',lw=1.1)
        for q,c,m in zip(P,(C2,) if len(P)==1 else (C1,C2),('s',) if len(P)==1 else ('o','s')):
            al=float(q['al'].replace('\u2212','-').lstrip('< ').split()[0]); a.plot(x,q['S']*(x/144)**al,'--',c=c,lw=1); a.errorbar(144,q['S'],.1*q['S'],fmt=m,ms=4,color=c,capsize=2,lw=1)
            for k,nu in (('g',200.),('w',325.),('r',887.5),('n',1400.)):
                if not q[k]: continue
                v,e=q[k]
                if v>=3*e or (n==173): a.errorbar(nu,v,e,fmt=m,ms=4,color=c,capsize=2,lw=1)
                else: u=max(v,0)+2*e; a.errorbar(nu,u,yerr=u*.33,uplims=True,fmt='_',ms=7,color=c,capsize=2,lw=1)
            t=q['al'].split(' \u00b1')[0]; t='steeper than '+t[2:] if t[0]=='<' else 'slope '+t
            if len(P)==1: a.text(.04,.06,t,transform=a.transAxes,fontsize=7.5,color='#8a3c10')
            elif m=='o': a.text(.97,.93,f"{q['part']}\n{t}",transform=a.transAxes,fontsize=7.5,color='#1a5a92',ha='right',va='top')
            else: a.text(.04,.06,f"{q['part']}\n{t}",transform=a.transAxes,fontsize=7.5,color='#8a3c10',va='bottom')
        a.set_xscale('log'); a.set_yscale('log'); a.set_xticks([150,400,1000]); a.set_xticklabels(['150','400','1,000']); a.set_yticks([10,100,1000]); a.set_yticklabels(['10','100','1,000']); a.set_ylim(3,1900); a.set_xlim(118,1750); a.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); a.set_title(f"{F[n]['no']}, {nm}",loc='left',pad=3)
    ax[0,0].text(1600,250,'ordinary radio\ngalaxy (\u22120.7)',fontsize=7,color='#5a5a5a',ha='right',va='bottom'); k=ax[1,2]; k.set_axis_off(); ax[0,2].tick_params(labelbottom=True)
    for y,c,m,t in ((.74,C1,'o','bright part'),(.58,C2,'s','the rest, or the whole')): k.plot([.08],[y],m,color=c,ms=4.5,transform=k.transAxes,clip_on=False); k.text(.15,y,t,transform=k.transAxes,fontsize=7.5,va='center')
    k.errorbar(.08,.40,yerr=.07,uplims=True,fmt='_',ms=7,color='#444444',capsize=2,lw=1,transform=k.transAxes); k.text(.15,.37,'limit: value plus\ntwice its error',transform=k.transAxes,fontsize=7.5,va='center')
    for a in (ax[1,0],ax[1,1],ax[0,2]): a.set_xlabel('frequency (MHz)')
    for a in ax[:,0]: a.set_ylabel('light (mJy)')
    fig.subplots_adjust(.085,.115,.99,.94,.07,.2); return fig
