"""Peyton-R2 and neutral hydrogen (HI4PI): is there a thread of hydrogen on the arc at any velocity, and does any hydrogen recede with a growing shell?"""
import sys, os, json, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, healpy as hp, gridpic; from scipy.spatial import cKDTree
z=np.load('.cache/hi_arc1024.npz'); v,T,ra,de=z['v'],z['T'],z['ra'],z['dec']; ra0,de0=99.5,33.1; x,y=map(np.asarray,gridpic.xy(ra0,de0,ra,de)); r=np.degrees(np.arccos(np.clip(np.sin(np.radians(de0))*np.sin(np.radians(de))+np.cos(np.radians(de0))*np.cos(np.radians(de))*np.cos(np.radians(ra-ra0)),-1,1)))
P=pd.read_csv('peyton3/tables/thread_paths.csv'); out={}
def strip(px,py,wc=.14,ws=(.32,.75)):
    d,i=cKDTree(np.stack([px,py],1)).query(np.stack([x,y],1),distance_upper_bound=ws[1]+.05); ins=(i>1)&(i<len(px)-2); c=ins&(d<wc); s=ins&(d>ws[0])&(d<ws[1]); return c,s
rng=np.random.default_rng(7); g=P[(P.number=='Peyton-R2')&(P.path=='drawn on the LOFAR map')]; px,py=map(np.asarray,gridpic.xy(ra0,de0,g.ra_deg.values,g.dec_deg.values)); c,s=strip(px,py); real=T[:,c].mean(1)-T[:,s].mean(1); mx,my=px.mean(),py.mean(); C=[]
while len(C)<300:
    a=rng.uniform(0,2*np.pi); dx,dy=rng.uniform(-6,6,2); qx=(px-mx)*np.cos(a)-(py-my)*np.sin(a)+mx+dx; qy=(px-mx)*np.sin(a)+(py-my)*np.cos(a)+my+dy
    if np.hypot(qx,qy).max()>11 or np.hypot(dx,dy)<.8: continue
    c1,s1=strip(qx,qy); C.append(T[:,c1].mean(1)-T[:,s1].mean(1))
C=np.array(C); q=np.percentile(C,[15.87,50,84.13],axis=0); sg=(q[2]-q[0])/2; Z=(real-q[1])/sg; o=np.argsort(-Z)[:12]; print('highest on the path:',[(round(float(v[i]),1),round(float(real[i]),3),round(float(Z[i]),1),int((C[:,i]>=real[i]).sum())) for i in o]); o=np.argsort(Z)[:6]; print('lowest:',[(round(float(v[i]),1),round(float(Z[i]),1)) for i in o])
# the same for sums over 6.4 km/s, and the highest value that each copy reaches anywhere
w=5; k=np.ones(w)/w; f=lambda a:np.apply_along_axis(lambda u:np.convolve(u,k,'same'),-1,a); rs,Cs=f(real),f(C); q=np.percentile(Cs,[15.87,50,84.13],axis=0); s2=(q[2]-q[0])/2; Z2=(rs-q[1])/s2; ZC=((Cs-q[1])/s2).max(1); print('over 6.4 km/s: highest %.1f sigma at %.1f km/s; %d of 300 copies reach as high somewhere'%(Z2.max(),v[Z2.argmax()],(ZC>=Z2.max()).sum()))
# receding gas: column inside 3 degrees, against discs of the same size around the circle
def col(m,a,b): k=(v>a)&(v<b); return float(T[k][:,m].mean(1).sum()*1.288215*1.823e18)
for a,b in ((40,165),(50,165),(50,110),(60,165)):
    i0=col(r<3,a,b); D=[]
    for t in np.radians(np.arange(0,360,30)): m=np.hypot(x-8.6*np.cos(t),y-8.6*np.sin(t))<3; D.append(col(m,a,b))
    D=np.array(D)/1e18; print(f'{a} to {b} km/s: inside {i0/1e18:.2f}e18, twelve discs outside: median {np.median(D):.2f}, scatter {np.std(D):.2f}, lowest {D.min():.2f}, highest {D.max():.2f}')
    out[f'{a}-{b}']=dict(inside=i0/1e18,discs=D.tolist())
json.dump(dict(out=out,v=v.tolist(),real=real.tolist(),sigma=Z.tolist()),open('.cache/fix/hi_arc.json','w'))
