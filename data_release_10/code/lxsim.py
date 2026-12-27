"""Peyton Survey X: made-up lenses for training and for the test of what the search can find. A real heavy galaxy keeps its own two pictures; the light of a made-up blue galaxy behind it is bent by a model lens and added."""
import numpy as np, cv2, lxlib as lx
from scipy.signal import fftconvolve
OS=3
def psf(fw,n=25):
    s=fw/lx.PX*OS/2.3548; m=n*OS//2; y,x=np.mgrid[-m:m+1,-m:m+1]; r2=x*x+y*y; k=.9*np.exp(-r2/(2*s*s))/(s*s)+.1*np.exp(-r2/(2*(2.6*s)**2))/((2.6*s)**2); return (k/k.sum()).astype('f4')     # a core and wings
def defl(x,y,te,q,pa,g=0.,gp=0.):
    c,s=np.cos(pa),np.sin(pa); u=x*c+y*s; v=-x*s+y*c; q=min(q,.98); b=te/np.sqrt(q); w=np.sqrt(1-q*q); ps=np.sqrt(q*q*u*u+v*v)+1e-6
    a=b*q/w*np.arctan(w*u/ps); d=b*q/w*np.arctanh(np.clip(w*v/ps,-.999999,.999999)); ax=a*c-d*s; ay=a*s+d*c
    return ax+g*(np.cos(2*gp)*x+np.sin(2*gp)*y), ay+g*(np.sin(2*gp)*x-np.cos(2*gp)*y)
def source(x,y,re,q,pa,n,rng,clumps):
    def ser(X,Y,re,q,pa,n):
        c,s=np.cos(pa),np.sin(pa); u=X*c+Y*s; v=-X*s+Y*c; r=np.sqrt(u*u*q+v*v/q); b=1.9992*n-.3271; return np.exp(-b*((r/re)**(1/n)-1))
    f=ser(x,y,re,q,pa,n); 
    for _ in range(clumps):
        a=rng.uniform(0,2*np.pi); d=re*rng.uniform(.3,1.5); f=f+rng.uniform(.3,1.5)*ser(x-d*np.cos(a),y-d*np.sin(a),re*rng.uniform(.12,.3),1.,0.,1.)
    return f
def draw(rng,th,z=None):
    """numbers of one made-up lens"""
    te=float(np.clip(th*10**rng.normal(0,.12),.3,3.)); q=float(np.clip(rng.normal(.78,.14),.4,.97)); pa=rng.uniform(0,np.pi); g=abs(rng.normal(0,.05)); gp=rng.uniform(0,np.pi)
    b=te*np.sqrt(rng.uniform(0,1))*rng.uniform(.25,.95); a=rng.uniform(0,2*np.pi); m=rng.uniform(23.6,27.2)-0*th; re=float(np.clip(10**rng.normal(np.log10(.19)-.06*(m-25.),.2),.05,.6))
    return dict(te=te,q=q,pa=pa,g=g,gp=gp,bx=b*np.cos(a),by=b*np.sin(a),mag=float(m),re=re,sq=rng.uniform(.4,1),spa=rng.uniform(0,np.pi),n=rng.choice([1.,1.,1.5]),clumps=int(rng.integers(0,4)),color=float(np.clip(rng.normal(.7,.4),-.2,1.9)) if rng.random()<.78 else float(rng.uniform(1.8,4.2)))
ZF=23.9    # magnitudes: flux in microjansky; pictures in MJy/sr -> microjansky per pixel: 1 MJy/sr = 23.5045 microJy/arcsec2
def arcs(p,fwV,fwR,rng,x0,y0):
    n=2*lx.H*OS; g=(np.arange(n)+.5)/OS-.5; X,Y=np.meshgrid((g-x0)*lx.PX,(g-y0)*lx.PX); X=X.astype('f4'); Y=Y.astype('f4'); ax,ay=defl(X,Y,p['te'],p['q'],p['pa'],p['g'],p['gp']); sx,sy=X-ax-p['bx'],Y-ay-p['by']; s0=rng.bit_generator.state
    f=source(sx,sy,p['re'],p['sq'],p['spa'],p['n'],rng,p['clumps']); rng.bit_generator.state=s0
    u=np.linspace(-6*p['re'],6*p['re'],121); U,W=np.meshgrid(u,u); tot=source(U,W,p['re'],p['sq'],p['spa'],p['n'],rng,p['clumps']).sum()*(u[1]-u[0])**2       # light of the source without a lens
    F=10**(-.4*(p['mag']-ZF)); I=f*F/tot/23.5045                      # MJy/sr on the fine grid
    mu=float(f.sum()*(lx.PX/OS)**2/tot)
    def bl(a,fw): s=fw/lx.PX*OS/2.3548; return .9*cv2.GaussianBlur(a,(0,0),s)+.1*cv2.GaussianBlur(a,(0,0),2.6*s)
    I=I.astype('f4'); kV=bl(I,fwV); kR=bl(I,fwR); dn=lambda a: a.reshape(2*lx.H,OS,2*lx.H,OS).mean((1,3)).astype('f4')
    return dn(kV),dn(kR)*10**(.4*p['color']),mu
