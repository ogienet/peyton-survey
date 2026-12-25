"""One picture for each find in our galaxy, in two panels: LOFAR's radio light (compact sources removed) in orange, and the light of oxygen, sulfur or hydrogen (NSNS DR0.2, S. Ziegenbalg) in blue.
The two lights are never mixed in one panel, because LoTSS (CC BY-SA 4.0) and the NSNS (CC BY-NC-SA 4.0) have different licenses."""
import sys, os; sys.path.insert(0, os.getcwd())
import numpy as np, healpy as hp; from scipy import ndimage as nd; from PIL import Image, ImageDraw, ImageFont
from shapepics import matplotlib_font
N=1000; GAP=8
def grid(ra,dec,wx,wy,nx,ny):
    gx=((np.arange(nx)+.5)/nx-.5)*wx; gy=((np.arange(ny)+.5)/ny-.5)*wy; X,Y=np.meshgrid(-gx,gy); r,q=np.radians(X),np.radians(Y); a0,d0=np.radians(ra),np.radians(dec); den=np.cos(d0)-q*np.sin(d0)
    return np.degrees(a0+np.arctan2(r,den))%360,np.degrees(np.arctan2(np.sin(d0)+q*np.cos(d0),np.hypot(r,den)))
def norm(v,w,sm,wide):
    a=nd.gaussian_filter(v*w,sm); b=nd.gaussian_filter(w,sm); f=np.where(b>.12,a/np.maximum(b,.12),0); ok=b>.12; c=np.clip(f,*np.percentile(f[ok],[2,90])); B=nd.gaussian_filter(np.where(ok,c,0),wide)/np.maximum(nd.gaussian_filter(ok.astype(float),wide),.05); f=np.where(ok,f-B,0); s=1.48*np.median(np.abs(f[ok]-np.median(f[ok]))); return f/s,ok
def ramp(x,lo,hi,p,k,cols):
    x=np.clip((x-lo)/(hi-lo),0,1)**p; return np.stack([np.interp(x,k,c) for c in cols],-1)
blue=lambda x,lo,hi: ramp(x,lo,hi,.75,[0,.3,.65,1],([0,.03,.25,.85],[0,.22,.62,.97],[0,.42,.88,1.]))
orange=lambda x,lo,hi: ramp(x,lo,hi,1.,[0,.3,.6,1.],([0,.6,1.,1.],[0,.17,.5,.9],[0,.02,.07,.6]))
def picture(ra,dec,size,light,path,V,W,split='v',sm=2.4,lo=1.0,hi=7.0,olo=.6,ohi=9.0,wide=.22,pad=1.25):
    """size: degrees along the long side of a panel. split 'v': side by side, 'h': one above the other."""
    k=N/size/60; nx,ny=((N-GAP)//2,N) if split=='v' else (N,(N-GAP)//2); mx,my=int(nx*pad),int(ny*pad)      # a wider field is computed and cut, so that the background near the edge is fair
    A,D=grid(ra,dec,mx/N*size,my/N*size,mx,my); p=hp.ang2pix(4096,A,D,nest=True,lonlat=True); w=np.minimum(W[p],64)/64.; v=np.where(W[p]>0,V[p]/np.maximum(W[p],1),0); f,ok=norm(v,w,sm*k,wide*N)
    M=np.load(f'.cache/nsns_{light}_o12.npy',mmap_mode='r').reshape(-1); o=M[p].astype(np.float32); bad=~np.isfinite(o); o[bad]=0; med=nd.median_filter(o,int(max(3,round(5*k)))|1); o=np.where(np.abs(o-med)>3*np.std(o-med),med,o); g,_=norm(o,(~bad).astype(float),1.1*k,wide*N*1.4)
    x0,y0=(mx-nx)//2,(my-ny)//2; cutout=lambda im: Image.fromarray((np.clip(im+.025,0,1)[y0:y0+ny,x0:x0+nx][::-1]*255).astype(np.uint8))
    P=[cutout(orange(f,lo,hi)),cutout(blue(g,olo,ohi))]; T=['radio',{'oiii':'oxygen','sii':'sulfur','halpha':'hydrogen'}[light]]
    b=2 if size>7 else 1 if size>3 else .5; px=b/size*N; F=ImageFont.truetype(matplotlib_font(),27); S=Image.new('RGB',(N,N),(58,62,70))
    for i,(im,t) in enumerate(zip(P,T)):
        d=ImageDraw.Draw(im); d.text((28,22),t,fill=(255,255,255),font=F,stroke_width=3,stroke_fill=(6,6,6))
        if i==0: d.line([(30,ny-32),(30+px,ny-32)],fill=(255,255,255),width=4); d.text((30,ny-74),f"{b:g}\u00b0" if b>=1 else "30\u2032",fill=(255,255,255),font=F,stroke_width=3,stroke_fill=(6,6,6))
        S.paste(im,(i*(nx+GAP),0) if split=='v' else (0,i*(ny+GAP)))
    S.save(path,quality=86); return S
#   number, ra, dec, size, light, split, settings: positions of the catalog, moved a little where the thread would leave its panel
JOBS=[(1,115.8,24.3,9.2,'oiii','v',{}),(2,102.2,37.3,8.8,'sii','h',{}),(3,30.4,66.75,3.6,'halpha','h',{}),(4,81.8,50.7,4.6,'sii','h',{}),(5,318.6,19.6,5.6,'oiii','v',{}),(6,108.9,27.4,4.2,'oiii','v',{}),(7,330.141,59.28,1.9,'halpha','v',dict(sm=1.0,wide=.75,lo=.4,hi=4.5,olo=1.0,ohi=7))]
if __name__=='__main__':
    V=np.load('.cache/coarse_V.npy',mmap_mode='r').reshape(-1); W=np.load('.cache/coarse_W.npy',mmap_mode='r').reshape(-1); C=Image.new('RGB',(4*404,2*404))
    for i,(n,ra,de,s,l,sp,kw) in enumerate(JOBS):
        im=picture(ra,de,s,l,f'gallery3/img/x-{n:02d}.jpg',V,W,split=sp,**kw); C.paste(im.resize((400,400),Image.LANCZOS),((i%4)*404,(i//4)*404)); print(n,round(os.path.getsize(f'gallery3/img/x-{n:02d}.jpg')/1e3),'kB',flush=True)
    C.save('.cache/wide/pics7.jpg',quality=88)
