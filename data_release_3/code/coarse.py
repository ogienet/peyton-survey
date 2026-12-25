"""Sky map for large faint shells: compact sources masked, then averaged 8 by 8 (order 12, 51.5 arcsec pixels)."""
import numpy as np, healpy as hp, rlib, os, io
from scipy import ndimage as nd
from glowfind import flux, bgnoise, med7
def one(n):
    """works on the tile's own pixel grid; returns 64 by 64 sums and weights in nested order"""
    try:
        L=rlib.grey('low',int(n)); H=rlib.grey('high',int(n))
        if L is None: return n,None,None
        l=flux(L); void=~np.isfinite(l); bl,sl=bgnoise(l,64)
        if bl is None: return n,None,None
        m=np.zeros(l.shape,bool)
        if H is not None:
            h=flux(H); bh,sh=bgnoise(h,64)
            if bh is not None: h0=np.nan_to_num(h-bh); med=med7(np.ascontiguousarray(H)).astype(np.float32)/255*1.7-.5-bh; m=nd.binary_dilation((h0-med)>5*sh,iterations=2)|nd.binary_dilation((h0>.9)&(med<.45),iterations=3)
        l0=np.nan_to_num(l); m|=nd.binary_dilation(l0-bl>np.maximum(6*sl,.75),iterations=2)      # everything bright, also extended
        w=(~m&~void).astype(np.float32); v=np.clip(l0,-.5,1.15)*w; o=np.empty(512*512,np.float32); q=o.copy(); si=rlib.sub_index().ravel(); o[si]=v.ravel(); q[si]=w.ravel()
        return n,o.reshape(4096,64).sum(1),q.reshape(4096,64).sum(1)
    except Exception as e: return n,None,repr(e)[:80]
def view(V,W,ra,dec,size,px=72.,sm=1.0,n=None):
    """picture from the order-12 map: size in degrees, px in arcsec, smoothing in pixels"""
    n=int(round(size*3600/px)); g=(np.arange(n)-(n-1)/2)*px/3600; X,Y=np.meshgrid(-g,g); r=np.radians(X); q=np.radians(Y); a0,d0=np.radians(ra),np.radians(dec); den=np.cos(d0)-q*np.sin(d0)
    A=np.degrees(a0+np.arctan2(r,den)); D=np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den))); p=hp.ang2pix(4096,A%360,D,nest=True,lonlat=True)
    v,w=V[p],W[p]; a=nd.gaussian_filter(v,sm); b=nd.gaussian_filter(w,sm); return np.where(b>4,a/np.maximum(b,4),np.nan)

def pic(V,W,ra,dec,size,px=72.,sm=1.2,n=None,lohi=(3,99.3),marks=()):
    from PIL import Image,ImageDraw; import matplotlib; cm=matplotlib.colormaps['inferno']
    f=view(V,W,ra,dec,size,px,sm); ok=np.isfinite(f)
    if ok.sum()<50: im=Image.new('RGB',f.shape[::-1])
    else:
        # take out slow changes over about a third of the picture, which are mostly the instrument's
        b=max(6,f.shape[0]/5); g=np.where(ok,np.clip(f,*np.nanpercentile(f,[1,97])),0); base=nd.gaussian_filter(g,b)/np.maximum(nd.gaussian_filter(ok.astype(float),b),.05); f=f-base; q=np.nanpercentile(f,lohi); im=Image.fromarray((cm(np.clip(np.nan_to_num((f-q[0])/(q[1]-q[0]+1e-9)),0,1))[::-1,:,:3]*255).astype(np.uint8))
    N=f.shape[0]; 
    if n: im=im.resize((n,n),Image.BICUBIC)
    d=ImageDraw.Draw(im); k=(n or N)/N
    for mra,mde,mr,txt in marks:
        r0,d0,r1,d1=map(np.radians,(ra,dec,mra,mde)); c=np.sin(d0)*np.sin(d1)+np.cos(d0)*np.cos(d1)*np.cos(r1-r0)
        if c<.9: continue
        x=np.degrees(np.cos(d1)*np.sin(r1-r0)/c)*3600/px; y=np.degrees((np.cos(d0)*np.sin(d1)-np.sin(d0)*np.cos(d1)*np.cos(r1-r0))/c)*3600/px; cx,cy=(N/2-x)*k,(N/2-y)*k; R=mr*60/px*k
        if -R<cx<(n or N)+R and -R<cy<(n or N)+R: d.ellipse([cx-R*1.25,cy-R*1.25,cx+R*1.25,cy+R*1.25],outline=(90,220,255)); d.text((cx-R*1.25,cy+R*1.25+1),txt,fill=(90,220,255))
    return im
def sheet(V,W,items,path,size=8.4,px=100.,n=300,cols=5,sm=1.2,marks=(),q=84):
    from PIL import Image,ImageDraw
    rows=-(-len(items)//cols); S=Image.new('RGB',(cols*(n+4),rows*(n+16)),(60,60,60)); d=ImageDraw.Draw(S)
    for i,it in enumerate(items):
        z=it.get('size',size); im=pic(V,W,it['ra'],it['dec'],z,it.get('px',px*z/size),sm,n,marks=marks); x,y=(i%cols)*(n+4),(i//cols)*(n+16); S.paste(im,(x,y+13)); d.text((x+2,y),str(it.get('label',i)),fill=(255,255,255))
    S.save(path,quality=q)
