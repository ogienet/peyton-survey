"""Second measurement at 408 MHz, step 4 of 4, by another instance of the AI that did not know which of the eight paths were real. It measures copies at like height above the plane and on like background, looks at the older mosaics, and makes the profiles across the paths."""
import os; os.chdir(os.environ.get('CS_WORKDIR',os.getcwd()))
exec(open('.cache/check408/ms.py').read())
from scipy.ndimage import maximum_filter
z=np.load('.cache/check408/maps.npz');m,w,prior,faint,mod=[z[k] for k in('m','w','prior','faint','mod')]
hi=np.maximum(prior,mod);R=m-mod;A=(R,hi>15);B=(m,hi>1.5)
vb=(prior>500)|(mod>500)|(np.where(np.isfinite(m),R,0)>150)|~np.isfinite(m);vb=maximum_filter(vb,size=41)
# older C mosaics put on the same grid
Cm=np.zeros((NY,NX));Cw=np.zeros((NY,NX));X,Y=np.meshgrid(np.arange(NX),np.arange(NY));L,Bb=xy2lb(X,Y)
for i in range(1,6):
    f=f'.cache/cgps408/CGPS_C{i}_408_MHz_image.fits';h=fits.getheader(f);d=np.nan_to_num(fits.getdata(f).squeeze().astype(float));q=np.nan_to_num(fits.getdata(f.replace('image','wght')).squeeze().astype(float))
    x=(L-h['CRVAL1'])/h['CDELT1']+512;y=(Bb-h['CRVAL2'])/h['CDELT2']+512;k=(x>=0)&(x<=1023)&(y>=0)&(y<=1023)
    dd=map_coordinates(d,[y[k],x[k]],order=1);ww=map_coordinates(q,[y[k],x[k]],order=1);Cm[k]+=dd*ww;Cw[k]+=ww
Cm=np.where(Cw>0,Cm/np.maximum(Cw,1e-9),np.nan)
rng=np.random.default_rng(7);casx,casy=lb2xy(111.73,-2.13)
for k,g in G.items():
    xy0=place(g,0,0,0);W0=np.median(w[np.rint(xy0[1]).astype(int),np.rint(xy0[0]).astype(int)])
    ii0=(np.rint(xy0[1]).astype(int),np.rint(xy0[0]).astype(int));bg0=np.nanmedian(R[ii0])
    cp=[];tr=0
    while len(cp)<1500 and tr<30000:
        tr+=1;r=6*np.sqrt(rng.random());f=2*np.pi*rng.random();th=2*np.pi*rng.random()
        if r<2*g['size']:continue
        dl,db=r*np.cos(f),r*np.sin(f)
        if abs(g['b0']+db-1)>7.5:continue
        xy=place(g,dl,db,th)
        if xy[0].min()<1 or xy[0].max()>NX-2 or xy[1].min()<1 or xy[1].max()>NY-2 or np.hypot(xy[0]-casx,xy[1]-casy).min()*D<3:continue
        ii=(np.rint(xy[1]).astype(int),np.rint(xy[0]).astype(int))
        if np.percentile(w[ii],10)<.4*W0 or vb[ii].mean()>.02:continue
        cp.append((db,np.nanmedian(R[ii]),meas(*A,g,xy)[0],meas(*B,g,xy)[0]))
    q=np.array(cp);near=np.abs(q[:,0])<1.5
    def st(x,c):
        c=c[np.isfinite(c)];a,b,d=np.percentile(c,[16,50,84]);return 'x %.2f sc %.2f sig %.1f high %d/%d p95 %.2f'%(x,(d-a)/2,(x-b)/((d-a)/2),(c>=x).sum(),len(c),np.percentile(c,95))
    xa=meas(*A,g,xy0)[0];xb=meas(*B,g,xy0)[0]
    print(k,'bg %.0f'%bg0,'ALL A',st(xa,q[:,2]),'| B',st(xb,q[:,3]));print('   |db|<1.5 A',st(xa,q[near,2]),'| B',st(xb,q[near,3]))
    simbg=np.argsort(np.abs(q[:,1]-bg0))[:400];print('   like background A',st(xa,q[simbg,2]))
    xo=meas(Cm-mod,hi>15,g,xy0)[0];xv=meas(R,(hi>15)|vb,g,xy0);print('   older mosaics A %.2f'%xo,' verybright zones masked A %.2f cov %.2f'%xv)
# profile across path, signed distance
p=pd.read_csv('.cache/check408/paths.csv');from scipy.spatial import cKDTree
for k,gg in p.groupby('path'):
    c=SkyCoord(gg.ra_deg.values,gg.dec_deg.values,unit='deg').galactic;l0,b0=c.l.deg.mean(),c.b.deg.mean();cb=np.cos(np.radians(b0))
    P=np.c_[(c.l.deg-l0)*cb,c.b.deg-b0];tt=np.linspace(0,len(P)-1,800);Q=np.c_[np.interp(tt,np.arange(len(P)),P[:,0]),np.interp(tt,np.arange(len(P)),P[:,1])]
    dQ=np.gradient(Q,axis=0);dQ/=np.hypot(*dQ.T)[:,None];nrm=np.c_[-dQ[:,1],dQ[:,0]];h=gg.inner_half_width_deg.iloc[0];s2=gg.side_to_deg.iloc[0]
    offs=np.arange(-s2,s2+.001,h*2/3);pr=[]
    for o in offs:
        S=Q+o*nrm;x,y=lb2xy(l0+S[:,0]/cb,b0+S[:,1]);v=map_coordinates(R,[y,x],order=1);ok=~(hi>15)[np.rint(y).astype(int),np.rint(x).astype(int)];pr.append(v[ok].mean())
    pr=np.array(pr);print(k,'step %.3f'%(h*2/3),(pr-np.median(pr)).round(1))
