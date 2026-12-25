"""Features of the faint glow around a position, from the preview pictures. Pictures are 8 by 8 arcminutes, 6 arcsec a pixel."""
import numpy as np, rlib, healpy as hp
from scipy import ndimage as nd
N=80; PX=6.0; G=(np.arange(N)-(N-1)/2)*PX; XX,YY=np.meshgrid(G,G); RR=np.hypot(XX,YY)
def cut(ra,dec): return rlib.field('low',ra,dec,N*PX/60,PX,lut=False),rlib.field('high',ra,dec,N*PX/60,PX,lut=False)
def flux(a): 
    f=a.astype(np.float32)/255*1.7-.5; f[a==0]=np.nan; return f
def feats(L,H,reach):
    l=flux(L); h=flux(H); o={}
    if np.isfinite(l).mean()<.6 or np.isfinite(h).mean()<.6: return None
    bg=RR>max(110,min(reach*1.3,200)); q=np.nanpercentile(l[bg],[16,50]); sl=max(q[1]-q[0],.02); b0=q[1]; q=np.nanpercentile(h[bg],[16,50]); sh=max(q[1]-q[0],.012); bh=q[1]
    l0=np.nan_to_num(l-b0); h0=np.nan_to_num(h-bh)
    # compact sources: sharp peaks of the 6 arcsec picture that stand out against their own surroundings
    med=nd.median_filter(h0,size=7); pk=(h0-med)>5*sh; strong=(h0>.9)&(med<.45); m=nd.binary_dilation(pk,iterations=2)|nd.binary_dilation(strong,iterations=3); m|=nd.binary_dilation((l0>1.1)&(med<.12),iterations=1)
    w=(~m).astype(np.float32); s=2.5; num=nd.gaussian_filter(l0*w,s); den=nd.gaussian_filter(w,s); d=np.where(den>.25,num/np.maximum(den,.25),0)      # 35 arcsec smoothing
    sn=sl*20/np.sqrt(20**2+(2.355*s*PX)**2)*1.6                    # noise after smoothing; 1.6 for noise that is not independent
    z=d/sn; cen=RR<max(45,min(reach,120)); o['peak']=float(z[cen].max()); y,x=np.unravel_index(np.where(cen,z,-9).argmax(),z.shape)
    lab,n=nd.label(z>3); k=lab[y,x]
    if k==0: return {**o,'ok':0,'sl':sl,'sh':sh,'area':0.}
    r=lab==k; A=r.sum(); f=np.clip(d,0,None)*r; T=f.sum(); cx,cy=(f*XX).sum()/T,(f*YY).sum()/T; dx,dy=XX-cx,YY-cy
    a,b,c=(f*dx*dx).sum()/T,(f*dy*dy).sum()/T,(f*dx*dy).sum()/T; e=np.linalg.eigvalsh([[a,c],[c,b]]); o['axr']=float(np.sqrt(max(e[0],0)/e[1])) if e[1]>0 else 0
    q=np.hypot(dx,dy); eq=np.sqrt(A*PX*PX/np.pi); o['fill']=float(A*PX*PX/(np.pi*np.percentile(q[r],97)**2+1)); o['edge']=float((r&(RR>225)).any())
    ld=np.where(r&~m,l0,np.nan); o['sb']=float(np.nanmedian(ld)) if np.isfinite(ld).any() else 0; o['sat']=float(((l0>1.1)&r).sum()/A); o['masked']=float((m&r).sum()/A)
    o['hsb']=float(np.nanmedian(np.where(r&~m,h0,np.nan))) if (r&~m).any() else 0
    # brightness of the outer part of the glow against its middle, compact sources left out
    inn=(q<.45*eq)&~m; oo=(q>.6*eq)&(q<1.05*eq)&~m; o['rim']=float((np.mean(l0[oo])-np.mean(l0[inn]))/sl) if inn.sum()>3 and oo.sum()>8 else 0.
    P=np.array([np.mean(l0[(q>=i*12)&(q<(i+1)*12)&~m]) if ((q>=i*12)&(q<(i+1)*12)&~m).sum()>3 else np.nan for i in range(14)]); o['prof']=np.round(P,3).tolist()
    # does it look the same when turned
    def turn(ang):
        u=nd.shift(d,(-cy/PX,-cx/PX),order=1); t=nd.rotate(u,ang,reshape=False,order=1); k=RR<1.5*eq; k2=k&(RR>10); return np.corrcoef(u[k2],t[k2])[0,1] if k2.sum()>20 else 0
    o['sym']=float(np.nanmin([turn(90),turn(180),turn(270)])); o['brt']=float(np.nansum(np.clip(l0[RR<200],0,None))*PX*PX/(1.133*400)); return {**o,'ok':1,'sl':float(sl),'sh':float(sh),'area':A*PX*PX/3600,'eq':float(eq),'cx':float(cx),'cy':float(cy)}
def work(a):
    i,ra,dec,reach=a
    try:
        L,H=cut(ra,dec); f=feats(L,H,reach); return i,f,L,H
    except Exception as e: return i,{'err':repr(e)[:80]},None,None
