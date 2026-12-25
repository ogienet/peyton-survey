"""Ring detector. A small network learns to spot fake rings that are added to real LoTSS DR3 pictures (20 and 6 arcsec maps, 6 arcsec pixels),
among fake look-alikes (round glows without a hole, double lobes, single arcs) and all the real sources in the pictures. No known ring is used in training."""
import numpy as np, torch, torch.nn as nn, torch.nn.functional as F
DEV='cuda'; LO=(1.7/255,-0.5)
def lut(b): return b.float()*LO[0]+LO[1]                      # byte to mJy/beam
class Conv(nn.Module):
    def __init__(s,a,b,st=1,d=1):
        super().__init__(); s.c=nn.Conv2d(a,b,3,st,d,d,bias=False); s.n=nn.GroupNorm(8,b)
    def forward(s,x): return F.silu(s.n(s.c(x)),inplace=True)
class Net(nn.Module):
    def __init__(s,w=32):
        super().__init__(); s.a=nn.Sequential(Conv(3,w),Conv(w,w)); s.b=nn.Sequential(Conv(w,2*w,2),Conv(2*w,2*w)); s.c=nn.Sequential(Conv(2*w,4*w,2),Conv(4*w,4*w),Conv(4*w,4*w,1,2)); s.d=nn.Sequential(Conv(4*w,6*w,2),Conv(6*w,6*w),Conv(6*w,6*w,1,2))
        s.u=Conv(6*w,4*w); s.v=nn.Sequential(Conv(8*w,4*w),Conv(4*w,4*w)); s.p=Conv(4*w,2*w); s.q=nn.Sequential(Conv(4*w,2*w),Conv(2*w,2*w)); s.o=nn.Conv2d(2*w,1,1); nn.init.constant_(s.o.bias,-5.)
    def forward(s,x):
        a=s.a(x); b=s.b(a); c=s.c(b); d=s.d(c); u=s.v(torch.cat([F.interpolate(s.u(d),scale_factor=2,mode='nearest'),c],1)); u=s.q(torch.cat([F.interpolate(s.p(u),scale_factor=2,mode='nearest'),b],1)); return s.o(u)[:,0]
def prep(L,H,sl,sh,empty):
    """two flux pictures to network input: brightness in units of the local noise, compressed; third channel marks missing sky"""
    f=lambda v,s: torch.asinh(v/s[:,None,None]/2)
    return torch.stack([f(L,sl).masked_fill(empty,0),f(H,sh).masked_fill(empty,0),empty.float()],1)
def U(n,a,b): return torch.rand(n,device=DEV)*(b-a)+a
def LU(n,a,b): return torch.exp(U(n,np.log(a),np.log(b)))
def smooth_noise(n,N,s):
    k=max(2,int(np.ceil(N/s))); return F.interpolate(torch.randn(n,1,k,k,device=DEV),size=(N,N),mode='bicubic',align_corners=False)[:,0]
def grid(N): g=torch.arange(N,device=DEV).float()-(N-1)/2; return torch.meshgrid(g,g,indexing='ij')
def beams(I_w,w,px):
    """peak loss of a feature of width w (arcsec) in the two beams"""
    return I_w
def ring(n,N,px,sl,cx,cy,kind,R=None,snr=None,sc=1):
    """n fake objects on N by N pictures of px arcsec pixels; kind 0 ring, 1 round glow, 2 double lobe, 3 single arc. Returns low and high map brightness in mJy/beam"""
    Y,X=grid(N); X=X[None]-cx[:,None,None]; Y=Y[None]-cy[:,None,None]; pa=U(n,0,np.pi); c,s=torch.cos(pa)[:,None,None],torch.sin(pa)[:,None,None]; x=(X*c+Y*s)*px; y=(-X*s+Y*c)*px
    ax=U(n,.62,1.)[:,None,None]; p=px/6.*sc; R=LU(n,21,85)*p if R is None else R; R=R[:,None,None]; r=torch.sqrt(x**2+(y/ax)**2); th=torch.atan2(y/ax,x)
    A=torch.minimum((LU(n,1.3,13.) if snr is None else snr)*sl,LU(n,.35,1.3)); jv=U(n,1,1.9)[:,None,None]; out=[]
    w=(LU(n,6,30)*p)[:,None,None]; m1=U(n,0,.75)[:,None,None]; m2=U(n,0,.6)[:,None,None]; t1=U(n,0,6.28)[:,None,None]; t2=U(n,0,6.28)[:,None,None]; mod=(1+m1*torch.cos(th-t1))*(1+m2*torch.cos(2*(th-t2)))
    gap=torch.ones_like(mod)
    for _ in range(2):
        tg=U(n,0,6.28)[:,None,None]; wg=U(n,.15,.55)[:,None,None]; dg=(torch.rand(n,device=DEV)<.35).float()[:,None,None]*U(n,.6,1.)[:,None,None]; dth=torch.remainder(th-tg+np.pi,2*np.pi)-np.pi; gap=gap*(1-dg*torch.exp(-.5*(dth/wg)**2))
    fill=(U(n,0,.8)*(torch.rand(n,device=DEV)<.8).float())[:,None,None]; cl=((1+U(n,0,.9)[:,None,None]*smooth_noise(n,N,3.2*float((R.mean()/45).clamp(1,8))).clamp(-1.1,2.5))*(1+U(n,0,.6)[:,None,None]*smooth_noise(n,N,8*float((R.mean()/45).clamp(1,8))).clamp(-1.2,2.2))).clamp(min=0); k=kind[:,None,None]
    sep=R*U(n,.8,1.6)[:,None,None]; bw=LU(n,14,34)[:,None,None]*p; rt=U(n,.4,1.)[:,None,None]; ex=U(n,.6,1.6)[:,None,None]; aw=U(n,.5,1.1)[:,None,None]
    for b in (20.,6.):
        be=np.sqrt(b*b+(.9*px)**2 if px>6 else b*b); W=torch.sqrt(w*w+be*be); g=torch.exp(-.5*((r-R)/(W/2.355))**2)*(w/W); disc=torch.sigmoid((R-r)/(W/3.2))
        I0=(g*mod*gap+fill*.55*disc)*cl
        Wd=torch.sqrt((R*1.1)**2+be*be); I1=torch.exp(-(r/(Wd*.75))**ex.add(.9))*cl
        W2=torch.sqrt(bw*bw+be*be); bl=lambda x0:torch.exp(-.5*(((x-x0)/W2*2.355)**2+((y)/(W2*1.15)*2.355)**2)); I2=(bl(sep)+rt*bl(-sep))*(bw/W2)**2*1.3*cl
        dth=torch.remainder(th-t1+np.pi,2*np.pi)-np.pi; I3=torch.exp(-.5*((r-R)/(W/2.355))**2)*(w/W)*torch.exp(-.5*(dth/aw)**2)*1.4*cl
        I=torch.where(k==0,I0,torch.where(k==1,I1,torch.where(k==2,I2,I3))).clamp(min=0); out.append(I*(b/20.)**2*(jv if b<10 else 1))
    ref=out[0].flatten(1).quantile(.97,1).clamp(min=1e-4)[:,None,None]; ws=(A[:,None,None]/ref); L=out[0]*ws; H=out[1]*ws
    # a point source in the middle (host galaxy) or a core
    q=(torch.rand(n,device=DEV)<.6).float()*LU(n,.1,4.); rp=(X*px)**2+(Y*px)**2
    for i,b in enumerate((20.,6.)):
        be=np.sqrt(b*b+(.9*px)**2 if px>6 else b*b); P=q[:,None,None]*torch.exp(-rp/(2*(be/2.355)**2))
        if i==0: L=L+P
        else: H=H+P
    return L,H
class Data:
    """real sky pictures held on the card; gives random crops, half of them with fake objects"""
    def __init__(s,L,H,glow,seed=0):
        s.L=torch.as_tensor(L).to(DEV); s.H=torch.as_tensor(H).to(DEV); s.n,s.N=s.L.shape[0],s.L.shape[1]; s.glow=torch.as_tensor(glow).to(DEV).float()   # glow: field, row, column
        torch.manual_seed(seed)
    def crops(s,n,N,sc):
        M=N*sc; f=torch.randint(0,s.n,(n,),device=DEV); r=torch.randint(0,s.N-M+1,(n,),device=DEV); c=torch.randint(0,s.N-M+1,(n,),device=DEV); k=torch.rand(n,device=DEV)<.5; j=torch.randint(0,len(s.glow),(n,),device=DEV); g=s.glow[j]
        o=((torch.rand(n,2,device=DEV)-.5)*M*.8); f=torch.where(k,g[:,0].long(),f); r=torch.where(k,(g[:,1]-M/2+o[:,0]).long().clamp(0,s.N-M),r); c=torch.where(k,(g[:,2]-M/2+o[:,1]).long().clamp(0,s.N-M),c)
        ii=torch.arange(M,device=DEV); R=(r[:,None]+ii)[:,:,None]; C=(c[:,None]+ii)[:,None,:]; lb=s.L[f[:,None,None],R,C]; hb=s.H[f[:,None,None],R,C]; e=lb==0; L=lut(lb).masked_fill(e,0); H=lut(hb).masked_fill(hb==0,0)
        if sc>1:
            v=(~e).float()[:,None]; w=F.avg_pool2d(v,sc); L=(F.avg_pool2d(L[:,None]*v,sc)/w.clamp(min=.2))[:,0]; H=(F.avg_pool2d(H[:,None]*v,sc)/w.clamp(min=.2))[:,0]; e=w[:,0]<.5; L=L.masked_fill(e,0); H=H.masked_fill(e,0)
        return L,H,e
def stats(v,e):
    """robust centre and noise of each picture"""
    x=v.masked_fill(e,float('nan')).flatten(1); x=x[:,::3]; q=torch.nanquantile(x,torch.tensor([.16,.5],device=v.device),1); return torch.nan_to_num(q[1]),torch.nan_to_num(q[1]-q[0],nan=.1).clamp(min=.004)
def pool(v,e,sc):
    """average down by sc, leaving out empty sky"""
    g=(~e).float()[:,None]; w=F.avg_pool2d(g,sc); x=(F.avg_pool2d(v[:,None]*g,sc)/w.clamp(min=.2))[:,0]; e2=w[:,0]<.5; return x.masked_fill(e2,0),e2
def rnd(v):
    """the same 8-bit steps and the same ceiling as the public preview pictures"""
    return ((v.clamp(-.5,1.2)+.5)*(255/1.7)).round().clamp(1,255)*LO[0]+LO[1]
def batch(D,n,N=128,sc=1,snr=None,R=None,only=None,off=.32):
    """fake objects are added at the full sharpness of the pictures, rounded to 8 bits like the real ones, and only then averaged down"""
    M=N*sc; L,H,e=D.crops(n,M,1); ml,sl=stats(L[:,::sc,::sc],e[:,::sc,::sc]); mh,sh=stats(H[:,::sc,::sc],e[:,::sc,::sc]); T=torch.zeros(n,N//2,N//2,device=DEV); Y,X=grid(N//2); info=[]
    sets=2 if only is None else 1; q8=sc*2.
    for q in range(sets):
        kind=torch.multinomial(torch.tensor([.5,.17,.2,.13],device=DEV),n,True) if only is None else torch.full((n,),only,device=DEV); on=(torch.rand(n,device=DEV)<(.62 if q==0 else .3)) if only is None else torch.ones(n,dtype=torch.bool,device=DEV)
        cx,cy=U(n,-M*off,M*off),U(n,-M*off,M*off); RR=(LU(n,21,85) if R is None else R)*sc; l,h=ring(n,M,6.,sl/(1 if sc==1 else sc*.8),cx,cy,kind,R=RR,snr=snr,sc=sc); m=on.float()[:,None,None]; L=L+l*m; H=H+h*m
        if only is None and q==0:
            dbl=on&(kind==0)&(torch.rand(n,device=DEV)<.2); an=U(n,0,6.28); d=U(n,5,11)*sc; c2,y2=cx+d*torch.cos(an),cy+d*torch.sin(an); l,h=ring(n,M,6.,sl,c2,y2,kind*0,R=RR,sc=sc); m=dbl.float()[:,None,None]; L=L+l*m; H=H+h*m
            T=torch.maximum(T,torch.exp(-((X-c2[:,None,None]/q8)**2+(Y-y2[:,None,None]/q8)**2)/(2*1.6**2))*m)
        rr=(on&(kind==0)).float()[:,None,None]; T=torch.maximum(T,torch.exp(-((X-cx[:,None,None]/q8)**2+(Y-cy[:,None,None]/q8)**2)/(2*1.6**2))*rr); info.append((cx/sc,cy/sc,on,kind))
    L=rnd(L).masked_fill(e,0); H=rnd(H).masked_fill(e,0)
    if sc>1: L,e2=pool(L,e,sc); H,_=pool(H,e,sc)
    else: e2=e
    ml,sl=stats(L,e2); mh,sh=stats(H,e2); x=prep(L-ml[:,None,None],H-mh[:,None,None],sl,sh,e2)
    if only is None:
        k=int(torch.randint(0,4,(1,)));  x=torch.rot90(x,k,(2,3)); T=torch.rot90(T,k,(1,2))
        if torch.rand(1)<.5: x=x.flip(3); T=T.flip(2)
    return x,T,info
def loss(o,T):
    """focal loss on a heat map (as in CenterNet)"""
    p=torch.sigmoid(o).clamp(1e-5,1-1e-5); pos=T>.93; a=-(1-p)**2*torch.log(p)*pos; b=-(1-T)**4*p**2*torch.log(1-p)*(~pos); return (a.sum()+b.sum())/pos.sum().clamp(min=1)
