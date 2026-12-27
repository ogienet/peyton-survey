"""Peyton Survey, Roman rounds: helpers that need no notebook. A cutout is a dict: g (number in the list), h (half width in pixels), raw (list of sky-subtracted
squares, one for each filter, missing pixels NaN), bands, noise (one sigma of a pixel), keys (files), x, y (place in the mosaic). Lengths are in arcseconds."""
import numpy as np, cv2
from scipy import ndimage as ndi
from scipy.ndimage import maximum_filter
from scipy.spatial import ConvexHull, cKDTree
from PIL import Image, ImageDraw, ImageFont
PXA=.055
REFB=('f158','f146','f129','f184','f106','f213','f087','f062')
ZP_SB=-2.5*np.log10(1e6/3631)+2.5*np.log10(206264.806**2)          # MJy/sr -> AB mag per square arcsecond
ZP_PIX=-2.5*np.log10(1e6*(PXA/206264.806)**2/3631)                 # sum of MJy/sr pixels -> AB mag
FN=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf',13)
MG=np.array([15.5,16.5,17.5,18.5,19.5,20.5,21.5,22.5,23.5,24.5])   # how far a star's light reaches at 25 and 24 mag per square arcsecond, measured in round seven (F158)
R25=np.array([5.5,3.8,3.3,2.8,2.2,1.4,.92,.60,.45,.36]); R24=np.array([3.7,3.4,2.85,2.05,1.35,.80,.56,.44,.36,.29])
E8=np.ones((3,3))
def xyz(ra,de): ra=np.radians(np.asarray(ra,float)); de=np.radians(np.asarray(de,float)); return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
def asec(d): return np.degrees(2*np.arcsin(np.asarray(d)/2))*3600
def ref(r): b=next(f for f in REFB if f in r['bands']); return b,r['bands'].index(b)
def disk(rad): y,x=np.ogrid[-rad:rad+1,-rad:rad+1]; return (x*x+y*y)<=rad*rad+.5
def main(q):
    L,k=ndi.label(q,E8)
    if not k: return q
    a=np.bincount(L.ravel())[1:]; return L==(int(np.argmax(a))+1)
def gray(r,S=151,frac=.80,Q=8.,k=9.,div=20.,black=1.0,sm=.7,peak_q=92,mirror=False,w=None):
    """gray picture, north up and east left if the cutout is not mirrored (mirror=True turns a mirrored one); w: width in arcseconds instead of frac"""
    b,j=ref(r); H=r['h']; h=int(max(40,round(H*frac))) if w is None else int(min(H,round(w/2/PXA))); a=np.nan_to_num(r['raw'][j])[H-h:H+h,H-h:H+h]; g=2*h/S
    if g<1.6: a=cv2.GaussianBlur(a,(0,0),sm+.25/max(g,.4))
    L=cv2.resize(a.astype('f4'),(S,S),interpolation=cv2.INTER_AREA if 2*h>S else cv2.INTER_CUBIC); z=np.r_[L[:6].ravel(),L[-6:].ravel(),L[:,:6].ravel(),L[:,-6:].ravel()]; md=np.median(z); m=1.4826*np.median(np.abs(z-md))+1e-9; m=min(m,r['noise'][j]*1.5)
    c=S//2; q=max(6,S//12); pk=np.percentile(L[c-q:c+q,c-q:c+q],peak_q); st=max(k*m,pk/div); v=np.arcsinh(Q*np.maximum(L-black*m,0)/st)/np.arcsinh(Q*max(pk,2.5*st)/st)
    v=np.flipud(np.clip(v*.93+.02,0,1)); v=v[:,::-1] if mirror else v; return (v*255).astype('u1')
def sheet(ims,labels,name,cols=10,S=153,q=87):
    A=np.zeros((-(-len(ims)//cols)*S,cols*S),'u1')
    for a,i in enumerate(ims):
        y,x=(a//cols)*S,(a%cols)*S; i=i if i.shape[0]==S-2 else cv2.resize(i,(S-2,S-2),interpolation=cv2.INTER_AREA); A[y:y+S-2,x:x+S-2]=i
    A=Image.fromarray(A); D=ImageDraw.Draw(A)
    for a,l in enumerate(labels): D.text(((a%cols)*S+3,(a//cols)*S+2),str(l),font=FN,fill=255,stroke_width=2,stroke_fill=0)
    A.save(name,quality=q)
def hull(q):
    y,x=np.nonzero(q); P=np.c_[x,y].astype(float)
    if len(P)<4: return 0.,0.
    try: C=ConvexHull(P); H=P[C.vertices]
    except Exception: return float(np.hypot(np.ptp(x),np.ptp(y))*PXA),float(len(x))
    return float(np.sqrt(((H[:,None]-H[None])**2).sum(-1)).max()*PXA),float(C.volume)
def outline(r,level=25.0,sig=1.5,seed=8):
    """the connected region around the middle that is brighter than `level` in the reference filter"""
    b,j=ref(r); a=r['raw'][j]; n=np.isnan(a); g=ndi.gaussian_filter(np.nan_to_num(a),sig); m=(g>10**(-.4*(level-ZP_SB)))&~n; L,k=ndi.label(m,E8); c=r['h']; yy,xx=np.ogrid[:2*c,:2*c]; d=(yy-c)**2+(xx-c)**2; z=d<=seed**2; i=np.unique(L[z&(L>0)])
    if len(i)==0:
        q=np.where(L>0,d,1e12); p=np.unravel_index(q.argmin(),q.shape)
        if q[p]>(1.5/PXA)**2: return None
        i=[L[p]]
    s=max(i,key=lambda t:(L==t).sum()); return L==s
def light(r,m): b,j=ref(r); return float(np.nansum(r['raw'][j][m]))
def mag(v): return float(ZP_PIX-2.5*np.log10(v)) if v>0 else np.nan
def measure(r,levels=(25.0,24.5,24.0,23.5,23.0)):
    """outline that does not run into the edge of the cutout; length, area, how full its hull is, brightness"""
    m=None
    for lv in levels:
        m=outline(r,lv)
        if m is None: continue
        ed=bool(m[0].any() or m[-1].any() or m[:,0].any() or m[:,-1].any())
        if not ed: break
    if m is None: return None
    l,ha=hull(m); v=light(r,m); return dict(level=lv,edge=ed,length=l,area=float(m.sum())*PXA**2,solid=float(m.sum()/max(ha,1)),mag=mag(v),mask=m)
def peaks(r,level,minpk=3.0):
    """bright points in the reference filter: place, share of the light within 2.5 and 4.5 pixels of that within 8, magnitude within 0.44 arcseconds"""
    b,j=ref(r); a=np.nan_to_num(r['raw'][j]); A=ndi.gaussian_filter(a,1.0); th=10**(-.4*(level-ZP_SB)); y,x=np.nonzero((A==maximum_filter(A,size=7))&(A>minpk*th)); o=[]; h=r['h']; Y,X=np.mgrid[:2*h,:2*h]
    for v,u in zip(y,x):
        if min(v,u)<20 or max(v,u)>2*h-21: continue
        s=np.s_[v-19:v+20,u-19:u+20]; d=(Y[s]-v)**2+(X[s]-u)**2; q=a[s]; sky=np.median(q[(d>14**2)&(d<=18**2)]); f2,f4,f7=[(q[d<=t**2]-sky).sum() for t in (2.5,4.5,8)]
        if f7>0: o.append((int(u),int(v),float(f2/f7),float(f4/f7),float(ZP_PIX-2.5*np.log10(f7))))
    return o
def rstar(m,lv):
    a=np.interp(m,MG,R25); b=np.interp(m,MG,R24); t=np.clip(25.0-lv,0,2.); return a+(b-a)*t if t<=1 else max(b*(1-.25*(t-1)),.2)
def without(m,r,spots,lv):
    """the outline without disks around stars at `spots` (u, v, magnitude): what stays, if it is big enough"""
    h=r['h']; Y,X=np.ogrid[:2*h,:2*h]; q=m.copy()
    for u,v,mg in spots: q&=~((Y-v)**2+(X-u)**2<=((rstar(mg,lv)+.05)/PXA)**2)
    L,k=ndi.label(q,E8)
    if not k: return q
    a=np.bincount(L.ravel())[1:]*PXA**2; keep=[i+1 for i,s in enumerate(a) if s>=max(.08*m.sum()*PXA**2,.15)]; return np.isin(L,keep)
def necks(m,rad=2):
    """the outline after every neck thinner than about 0.25 arcseconds is cut"""
    o=ndi.binary_opening(m,disk(rad))
    if not o.any(): return None
    return ndi.binary_dilation(main(o),iterations=3)&m
def lines(r,m,lv,Lw=45):
    """thin straight lines of light that touch the outline: strength and angle of the strongest one"""
    b,j=ref(r); a=np.nan_to_num(r['raw'][j]); H=r['h']; h=int(min(H,round((1.3*hull(m)[0]+5)/PXA/2+10))); s_=slice(H-h,H+h); a=a[s_,s_]; q=m[s_,s_]; d=ndi.gaussian_filter(a,1.0)-ndi.gaussian_filter(a,4.5); s=1.4826*np.median(np.abs(d-np.median(d)))+1e-9; d=np.clip(d/s,-2,3).astype('f4')
    big=ndi.binary_dilation(ndi.binary_opening(ndi.gaussian_filter(a,1.5)>10**(-.4*(lv-ZP_SB)),disk(5)),iterations=3); d[big]=0; near=ndi.binary_dilation(q,iterations=3).astype('f4'); best=(0.,0); c=(h-.5,h-.5)
    for an in range(0,180,3):
        M=cv2.getRotationMatrix2D(c,an,1.); R=cv2.warpAffine(d,M,(2*h,2*h),flags=cv2.INTER_LINEAR); N=cv2.warpAffine(near,M,(2*h,2*h),flags=cv2.INTER_NEAREST); v=float(np.where(cv2.blur(N,(Lw+8,1))>.02,cv2.blur(R,(Lw,1)),-9).max())
        if v>best[0]: best=(v,an)
    return best
def spike(r,m,sx,sy,seg=3.0):
    """does a thin line from the star at pixel (sx,sy) run into the outline? mean strength of the best radial line just outside it, on the star's side and beyond"""
    b,j=ref(r); a=np.nan_to_num(r['raw'][j]); H=r['h']; d=ndi.gaussian_filter(a,1.0)-ndi.gaussian_filter(a,4.5); s=1.4826*np.median(np.abs(d-np.median(d)))+1e-9; d=np.clip(d/s,-2,3).astype('f4'); y,x=np.nonzero(m); rr=np.hypot(x-sx,y-sy); D=np.hypot(y.mean()-sy,x.mean()-sx); t0=np.arctan2(y.mean()-sy,x.mean()-sx); dt=(np.arctan2(y-sy,x-sx)-t0+np.pi)%(2*np.pi)-np.pi
    if rr.min()<12: return None
    st=1/D; bn=np.round(dt/st).astype(int); o=[]
    for k in range(bn.min()-2,bn.max()+3):
        q=np.abs(bn-k)<=1
        if not q.any(): continue
        r0,r1=rr[q].min(),rr[q].max(); an=t0+k*st; v=[]
        for lo,hi in ((max(r0-seg/PXA,18),r0-3),(r1+3,r1+seg/PXA)):
            if hi-lo<14: v.append(np.nan); continue
            R=np.arange(lo,hi,1.); X=sx+R*np.cos(an); Y=sy+R*np.sin(an); ok=(X>1)&(X<2*H-2)&(Y>1)&(Y<2*H-2); v.append(float(ndi.map_coordinates(d,[Y[ok],X[ok]],order=1).mean()) if ok.sum()>=14 else np.nan)
        o.append(v)
    o=np.array(o,float); return (float(np.nanmax(o[:,0])) if np.isfinite(o[:,0]).any() else np.nan, float(np.nanmax(o[:,1])) if np.isfinite(o[:,1]).any() else np.nan) if len(o) else None
def show(r,S=250,w=None,m=None,mirror=False,star=(),**k):
    """RGB picture with the outline drawn"""
    w=w or min(2*r['h']*PXA,max(4.4,1.4*(hull(m)[0] if m is not None else 6.)+.6)); i=gray(r,S,w=w,mirror=mirror,**k); I=np.dstack([i]*3)
    if m is not None:
        H=r['h']; h=int(min(H,round(w/2/PXA))); q=m[H-h:H+h,H-h:H+h].astype('u1'); q=np.flipud(q); q=q[:,::-1] if mirror else q; q=cv2.resize(q.copy(),(S,S),interpolation=cv2.INTER_NEAREST); c,_=cv2.findContours(q,cv2.RETR_EXTERNAL,cv2.CHAIN_APPROX_NONE); I=np.ascontiguousarray(I); cv2.drawContours(I,c,-1,(255,140,40),1)
    return I
