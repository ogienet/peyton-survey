"""Second measurement at 408 MHz, step 3 of 4, by another instance of the AI that did not know which of the eight paths were real. It measures the eight paths and 600 moved copies of each in eight ways. Two of the ways are in tables/cgps_408_blind_check.csv."""
import os,time; os.chdir(os.environ.get('CS_WORKDIR',os.getcwd()))
while not os.path.exists('.cache/check408/inj.npz'): time.sleep(2)
time.sleep(3)
code='''
exec(open('.cache/check408/ck.py').read())
from scipy.ndimage import map_coordinates
p=pd.read_csv('.cache/check408/paths.csv')
G={}
for k,g in p.groupby('path'):
    c=SkyCoord(g.ra_deg.values,g.dec_deg.values,unit='deg').galactic
    l0,b0=c.l.deg.mean(),c.b.deg.mean();cb=np.cos(np.radians(b0))
    P=np.c_[(c.l.deg-l0)*np.cos(c.b.rad),c.b.deg-b0]     # +l direction, b
    h,s1,s2=g.iloc[0][['inner_half_width_deg','side_from_deg','side_to_deg']].astype(float)
    o=np.arange(-3,3,0.0125);U=np.stack(np.meshgrid(o,o),-1).reshape(-1,2)
    U=U[(np.abs(U[:,0])<np.abs(P[:,0]).max()+s2+.02)&(np.abs(U[:,1])<np.abs(P[:,1]).max()+s2+.02)]
    a=P[:-1];v=P[1:]-a;L=np.hypot(*v.T);cum=np.r_[0,np.cumsum(L)]
    t=((U[:,None]-a)*v).sum(-1)/L**2;tc=np.clip(t,0,1);q=a+tc[...,None]*v
    dd=np.hypot(*(U[:,None]-q).transpose(2,0,1));j=dd.argmin(1);i=np.arange(len(U))
    dist=dd[i,j];cr=v[j,0]*(U-a[j])[:,1]-v[j,1]*(U-a[j])[:,0];pos=(cum[j]+tc[i,j]*L[j])/cum[-1]
    end=((j==0)&(t[i,j]<0))|((j==len(L)-1)&(t[i,j]>1))
    cl=np.full(len(U),-1);cl[(dist<=h)]=0;cl[(dist>=s1)&(dist<=s2)&(cr>0)]=1;cl[(dist>=s1)&(dist<=s2)&(cr<=0)]=2;cl[end]=-1
    K=cl>=0;G[k]=dict(l0=l0,b0=b0,U=U[K],cl=cl[K],pos=pos[K],size=np.hypot(*P.T).max(),len=cum[-1],r2=s2)
def place(g,dl,db,th):
    c,s=np.cos(th),np.sin(th);U=g['U'];x=U[:,0]*c-U[:,1]*s+dl;y=U[:,0]*s+U[:,1]*c+db
    b=g['b0']+y;return lb2xy(g['l0']+x/np.cos(np.radians(b)),b)
def meas(R,mask,g,xy,seg=False):
    z=map_coordinates(R,[xy[1],xy[0]],order=1,mode='nearest')
    if mask is None: ok=np.isfinite(z)
    else: ok=np.isfinite(z)&~mask[np.rint(xy[1]).astype(int),np.rint(xy[0]).astype(int)]
    cl=g['cl'];mm=[z[ok&(cl==i)].mean() if (ok&(cl==i)).sum()>10 else np.nan for i in range(3)]
    cv=ok[cl==0].mean()
    if not seg: return mm[0]-.5*(mm[1]+mm[2]),cv
    sg=[]
    for q in range(6):
        kk=ok&(np.minimum((g['pos']*6).astype(int),5)==q);u=[z[kk&(cl==i)].mean() if (kk&(cl==i)).sum()>5 else np.nan for i in range(3)];sg.append(u[0]-.5*(u[1]+u[2]))
    return mm[0]-.5*(mm[1]+mm[2]),cv,mm[0]-mm[1],mm[0]-mm[2],np.round(sg,1)
'''
open('.cache/check408/ms.py','w').write(code);exec(code)
z=np.load('.cache/check408/maps.npz');m,w,prior,faint,mod=[z[k] for k in('m','w','prior','faint','mod')]
iz=np.load('.cache/check408/inj.npz');inj,mod2=iz['inj'],iz['mod2']
hi=np.maximum(prior,mod)
ways={'A fit-sub mask>15K':(m-mod,hi>15),'A2 same +faintLOFAR':(m-mod-faint,hi>15),'B mask>1.5K only':(m,hi>1.5),'B3 mask>3K':(m,hi>3),'C raw':(m,None),'D prior-sub mask>15K':(m-prior,hi>15),'E fit-sub nomask':(m-mod,None),'F fit-sub mask>5K':(m-mod,hi>5)}
from scipy.ndimage import maximum_filter,median_filter
res=np.where(np.isfinite(m),m-mod,0);bgm=median_filter(res,size=41)
print('smooth bg pctl',np.percentile(bgm,[5,50,95,99]))
vb=(prior>500)|(mod>500)|(res>150)|~np.isfinite(m)
vb=maximum_filter(vb,size=int(2*.3/D)+1)
rng=np.random.default_rng(1);out=[]
print('noise rms by',[ (round(q,1)) for q in np.nanpercentile(w,[5,50,95])])
casx,casy=lb2xy(111.73,-2.13)
for k,g in G.items():
    xy0=place(g,0,0,0);W0=np.median(w[np.rint(xy0[1]).astype(int),np.rint(xy0[0]).astype(int)])
    v0=vb[np.rint(xy0[1]).astype(int),np.rint(xy0[0]).astype(int)].mean()
    cp=[];tr=0
    while len(cp)<600 and tr<60000:
        tr+=1;r=6*np.sqrt(rng.random());f=2*np.pi*rng.random();th=2*np.pi*rng.random()
        if r<2*g['size']: continue
        dl,db=r*np.cos(f),r*np.sin(f)
        if abs(g['b0']+db-1)>7.5: continue
        xy=place(g,dl,db,th)
        if xy[0].min()<1 or xy[0].max()>NX-2 or xy[1].min()<1 or xy[1].max()>NY-2: continue
        if np.hypot(xy[0]-casx,xy[1]-casy).min()*D<3: continue
        ii=(np.rint(xy[1]).astype(int),np.rint(xy[0]).astype(int))
        if np.percentile(w[ii],10)<.4*W0 or vb[ii].mean()>.02: continue
        cp.append((dl,db,xy))
    print('\\n',k,'l %.2f b %.2f w %.2f verybright share here %.3f copies %d of %d tries; copy b %s'%(g['l0'],g['b0'],W0,v0,len(cp),tr,np.percentile([g['b0']+c[1] for c in cp],[5,50,95]).round(1) if cp else None),flush=True)
    for n_,(R,mk) in ways.items():
        x,cv,i1,i2,sg=meas(R,mk,g,xy0,True);c=np.array([meas(R,mk,g,q[2])[0] for q in cp]);c=c[np.isfinite(c)]
        a,b,d=np.percentile(c,[16,50,84]);sc=(d-a)/2
        print('%-22s x %6.2f med %5.2f sc %5.2f sig %5.1f high %d/%d cov %.2f sides %.1f %.1f seg %s'%(n_,x,b,sc,(x-b)/sc,(c>=x).sum(),len(c),cv,i1,i2,sg),flush=True)
        out.append((k,n_,x,b,sc,(x-b)/sc,(c>=x).sum(),len(c),cv))
    j0=meas(inj,None,g,xy0)[0];jA=meas(inj-(mod2-mod),hi>15,g,xy0)[0];print('injected %.2f recovered after refit %.2f'%(j0,jA))
pd.DataFrame(out,columns='path way x med sc sig nhigh n cov'.split()).to_csv('.cache/check408/results.csv',index=False)
