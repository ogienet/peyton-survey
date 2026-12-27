"""Second measurement at 408 MHz, step 1 of 4, by another instance of the AI that did not know which of the eight paths were real. It joins the five wide mosaics, reads the source lists (see cgps408src.py), and tests positions, beam and scale of the map on isolated compact sources. The paths are tables/cgps_408_blind_paths.csv, read here as .cache/check408/paths.csv."""
import os; os.chdir(os.environ.get('CS_WORKDIR',os.getcwd()))
code='''
import numpy as np,pandas as pd,os
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
D=0.015
L0=142.3075+512*D; B0=0.9925-512*D      # pixel 0,0
NX=1024+840*4; NY=1024
def lb2xy(l,b): return (L0-np.asarray(l))/D,(np.asarray(b)-B0)/D
def xy2lb(x,y): return L0-np.asarray(x)*D,B0+np.asarray(y)*D
def load():
    num=np.zeros((NY,NX));den=np.zeros((NY,NX));tiles={}
    for i in range(1,6):
        d=fits.getdata(f'.cache/cgps408/CGPS_MC{i}_408_MHz_image.fits').squeeze().astype(float)
        w=fits.getdata(f'.cache/cgps408/CGPS_MC{i}_408_MHz_wght.fits').squeeze().astype(float)
        ok=np.isfinite(d)&np.isfinite(w)&(w>0)
        o=840*(i-1);tiles[i]=(o,np.where(ok,d,np.nan),np.where(ok,w,0))
        num[:,o:o+1024]+=np.where(ok,d*w,0);den[:,o:o+1024]+=np.where(ok,w,0)
    with np.errstate(all='ignore'): m=num/den
    return m,den,tiles
def lists():
    n=pd.read_parquet('.cache/r7/nvss.parquet');n=n[n.dec>40]
    s=pd.read_parquet('.cache/cgps408/src_north.parquet',columns=['ra','dec','ftot','fpk','dcmaj'])
    out=[]
    for t in (n,s):
        c=SkyCoord(t.ra.values,t.dec.values,unit='deg').galactic
        t=t.assign(l=c.l.deg,b=c.b.deg)
        x,y=lb2xy(t.l,t.b);k=(x>-20)&(x<NX+20)&(y>-20)&(y<NY+20)
        out.append(t[k].reset_index(drop=True))
    return out
def npa(ra,dec):
    """direction of north in (east-of-l x, b) plane: returns unit vector (dl*cosb, db)"""
    c=SkyCoord(ra,dec,unit='deg').galactic;c2=SkyCoord(ra,np.asarray(dec)+0.01,unit='deg').galactic
    a=(c2.l.deg-c.l.deg)*np.cos(c.b.rad);b=c2.b.deg-c.b.deg;r=np.hypot(a,b);return a/r,b/r
def kperjy(dec): return 1.222e6/(0.408**2*168*168/np.sin(np.radians(dec)))
'''
open('.cache/check408/ck.py','w').write(code)
exec(code)
m,w,T=load()
for i in range(1,5):
    a=T[i][1][:,840:];b=T[i+1][1][:,:184];g=(T[i][2][:,840:]>1)&(T[i+1][2][:,:184]>1)
    d=(a-b)[g];print('overlap',i,i+1,g.sum(),np.nanpercentile(d,[16,50,84]).round(2))
n,s=lists();n.to_parquet('.cache/check408/n.parquet');s.to_parquet('.cache/check408/s.parquet');print(len(n),len(s))
p=pd.read_csv('.cache/check408/paths.csv')
for k,g in p.groupby('path'):
    c=SkyCoord(g.ra_deg.values,g.dec_deg.values,unit='deg').galactic;l0,b0=c.l.deg.mean(),c.b.deg.mean()
    f=lambda t:np.hypot((t.l-l0)*np.cos(np.radians(b0)),t.b-b0)<1
    a=n[f(n)];q=s[f(s)];print(k,round(l0,2),round(b0,2),'nvss/deg2 %.0f lofar/deg2 %.0f, >2mJy %.0f'%(len(a)/np.pi,len(q)/np.pi,(q.ftot>2).sum()/np.pi),'nvss brightest',a.s.nlargest(4).round().tolist())
# calibration: isolated compact sources
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
nx=np.c_[n.l*np.cos(np.radians(n.b)),n.b];sx=np.c_[s.l*np.cos(np.radians(s.b)),s.b]
tn=cKDTree(nx);ts=cKDTree(sx)
cand=np.where((n.s>60)&(n.maj<45)&(n.dec>50.5))[0];rows=[]
for i in cand:
    nb=[j for j in tn.query_ball_point(nx[i],0.13) if j!=i]
    if n.s.values[nb].sum()>0.05*n.s[i]: continue
    x0,y0=lb2xy(n.l[i],n.b[i])
    if not(12<x0<NX-12 and 12<y0<NY-12):continue
    q=ts.query_ball_point(nx[i],0.012);S144=s.ftot.values[q].sum()
    if S144<=0: continue
    al=np.log(n.s[i]/S144)/np.log(1400/144);S408=S144*(408/144)**al
    X,Y=np.meshgrid(np.arange(int(x0)-7,int(x0)+9),np.arange(int(y0)-7,int(y0)+9));Z=m[Y,X]
    if w[int(y0),int(x0)]<1 or not np.isfinite(Z).all():continue
    e=npa(n.ra[i],n.dec[i]);cb=np.cos(np.radians(n.b[i]))
    dl=-(X-x0)*D*cb*60;db=(Y-y0)*D*60
    ns=dl*e[0]+db*e[1];ew=dl*(e[1])-db*e[0]   # ew sign checked below
    sd=np.sin(np.radians(n.dec[i]))
    def mod(q): return q[0]*np.exp(-4*np.log(2)*(((ew-q[1])/(2.8*q[3]))**2+((ns-q[2])/(2.8/sd*q[4]))**2))+q[5]+q[6]*dl+q[7]*db
    r=least_squares(lambda q:(mod(q)-Z).ravel(),[Z.max()-np.median(Z),0,0,1,1,np.median(Z),0,0],loss='soft_l1',f_scale=2)
    r2=least_squares(lambda q:(mod([q[0],0,0,1,1,q[1],q[2],q[3]])-Z).ravel(),[Z.max()-np.median(Z),np.median(Z),0,0])
    rows.append((n.l[i],n.b[i],n.dec[i],n.s[i],S408,al,r.x[0],r.x[1],r.x[2],r.x[3],r.x[4],r2.x[0]/kperjy(n.dec[i])*1e3,r.x[0]*r.x[3]*r.x[4]/kperjy(n.dec[i])*1e3,w[int(y0),int(x0)]))
r=pd.DataFrame(rows,columns='l b dec s1400 s408 al amp de dn wx wy fit_fix fit_free wt'.split());r.to_csv('.cache/check408/cal.csv',index=False)
r=r[(r.wx.between(.5,2))&(r.wy.between(.5,2))]
r['q']=r.fit_fix/r.s408;r['qf']=r.fit_free/r.s408
print(len(r));print(r[['al','de','dn','wx','wy','q','qf']].quantile([.16,.5,.84]).round(3))
r['lb']=pd.cut(r.l,[84,92,100,108,116,124,132,140,150]);print(r.groupby('lb',observed=True)[['q','qf','de','dn','wx','wy']].median().round(3).assign(n=r.groupby('lb',observed=True).size()))
r['bb']=pd.cut(r.b,[-7,-3,0,3,5,9]);print(r.groupby('bb',observed=True)[['q','qf','de','dn','wx','wy']].median().round(3).assign(n=r.groupby('bb',observed=True).size()))
r['sb']=pd.qcut(r.s408,4);print(r.groupby('sb',observed=True)[['q','qf']].median())
