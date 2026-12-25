
"""Second check of the widest glows: light and sizes, measured by another instance of the AI with code of its own. The maps are cutouts of LoTSS DR3 (20 arcsecond and sharp) around each find, saved as .cache/check3/maps/R30_dr3-low.fits and so on."""
import second_check_maps as M, numpy as np, json
from astropy.io import fits; from astropy.wcs import WCS
from scipy import ndimage as nd
from scipy.spatial import ConvexHull
BEAM=1.1330900354567985*20.0**2          # arcsec^2 of the 20 arcsec beam
# islands of the sharp map that are part of the source itself (jets, inner lobes), by eye: (ra,dec)
OWN={'R30':[],'R31':[],'R32':[(271.9074,56.5310),(271.869,56.573),(271.848,56.600),(271.895,56.485),(271.89,56.455)],
'R33':[(69.7418,9.8926),(69.722,9.933),(69.768,9.862),(69.795,9.848)],'R34':[(330.7422,11.9389),(330.746,11.925),(330.735,11.960)],
'R35':[(73.82,59.86),(73.93,59.746),(74.00,59.726),(73.897,59.783),(73.797,59.800),(73.87,59.835),(73.885,59.81)],
'R36':[(261.92,58.445),(261.93,58.45),(261.90,58.45)],'R37':[]}
SEED={'R30':(113.43,23.08),'R31':(357.98,14.74),'R32':(271.95,56.72),'R33':(69.63,10.06),'R34':(330.68,11.94),'R35':(73.88,59.76),'R36':(261.90,58.46),'R37':(25.22,42.84)}
def islands(k,nsig=5.0,medbox=60.0):
    H,wh,ph,bh=M.load(k,'dr3-high'); H=np.where(np.isfinite(H),H,0)
    med=M.localmed(H,int(medbox/ph),int(medbox/ph/3)); R=H-med; s=M.localrms(R,int(180/ph),int(60/ph)); s=np.maximum(s,0.03)
    seed=R>nsig*s; low=R>2.0*s; lab,n=nd.label(low); keep=np.unique(lab[seed]); keep=keep[keep>0]
    own=set()
    for r,d in OWN[k]:
        x,y=wh.all_world2pix(r,d,0); xi,yi=int(round(float(x))),int(round(float(y))); b=lab[max(0,yi-8):yi+9,max(0,xi-8):xi+9]; u=np.unique(b[b>0]); own|=set(int(i) for i in u if i in keep)
    comp=np.isin(lab,[i for i in keep if int(i) not in own]); ownm=np.isin(lab,list(own)) if own else np.zeros_like(comp)
    return H,R,med,s,comp,ownm,wh,ph,bh
def to20(img,wh,ph,bh,wl,shape,flux=True):
    f=np.sqrt(20.0**2-bh**2)/2.3548/ph; C=nd.gaussian_filter(img,f)*((20.0**2/bh**2) if flux else 1.0)
    ny,nx=shape; yy,xx=np.mgrid[0:ny,0:nx]; ra,de=wl.all_pix2world(xx,yy,0); X,Y=wh.all_world2pix(ra,de,0); return nd.map_coordinates(C,[Y,X],order=1,mode='constant',cval=0)
def footprint(S,seedxy,thr):
    lab,n=nd.label(S>thr); x,y=seedxy; b=lab[y-12:y+13,x-12:x+13]; u=b[b>0]
    if len(u)==0: return np.zeros_like(S,bool)
    return lab==np.bincount(u).argmax()
def extent(mask,px):
    e=mask&~nd.binary_erosion(mask); y,x=np.nonzero(e); P=np.c_[x,y].astype(float); h=P[ConvexHull(P).vertices]
    D=np.hypot(h[:,None,0]-h[None,:,0],h[:,None,1]-h[None,:,1]); i,j=np.unravel_index(np.argmax(D),D.shape); return D[i,j]*px/60,h[i],h[j]
def measure(k,fwhm=60.0,nsig=3.0,verbose=True,field='dr3-low',cutsig=1.5,ring=(2.0,8.0)):
    L,wl,px,b=M.load(k,field); bad=~np.isfinite(L); L=np.where(bad,0,L)
    H,R,med,s,comp,own,wh,ph,bh=islands(k)
    comp=nd.binary_dilation(comp,iterations=2); 
    Cmod=to20(np.where(comp,R,0),wh,ph,bh,wl,L.shape); Omod=to20(np.where(own,R,0),wh,ph,bh,wl,L.shape)
    m0,sg=M.rob(L); mask=(Cmod>cutsig*sg)|bad; mask=nd.binary_dilation(mask,iterations=1)
    x,y=wl.all_world2pix(*SEED[k],0); sx=(int(round(float(x))),int(round(float(y))))
    zero=m0; 
    for it in range(4):                                  # footprint and zero level, a few rounds
        S,dw=M.nconv(L-zero,mask,fwhm/px); S=np.where(np.isfinite(S),S,0)
        out=None
        if it==0: _,sS=M.rob(S)
        fp=footprint(S,sx,nsig*sS); d=nd.distance_transform_edt(~fp)*px/60; rg=(d>ring[0])&(d<ring[1])&~mask&(Omod<cutsig*sg)
        # clip leftovers in the ring on the smoothed map
        zm,zs=M.clipstat(S[rg]); sS=zs; zero=zero+zm
        if abs(zm)<0.002: break
    S,dw=M.nconv(L-zero,mask,fwhm/px); fp=footprint(S,sx,nsig*sS)
    fill=np.where(mask,S,L-zero); fill=np.where(np.isfinite(fill),fill,0)
    area=fp.sum()*px**2; F=fill[fp].sum()*px**2/BEAM; Fun=(L-zero)[fp&~mask].sum()*px**2/BEAM; Fraw=(L-zero)[fp].sum()*px**2/BEAM
    fp1=nd.binary_dilation(fp,iterations=int(round(45/px)));  F1=fill[fp1].sum()*px**2/BEAM
    # wide light only: own jets cut out and filled from the sides
    om=nd.binary_dilation(Omod>cutsig*sg,iterations=1)
    S2,_=M.nconv(L-zero,mask|om,fwhm/px*1.5); f2=np.where(mask|om,np.where(np.isfinite(S2),S2,0),L-zero); W=f2[fp].sum()*px**2/BEAM; Wun=(L-zero)[fp&~mask&~om].sum()*px**2/BEAM
    ext,p1,p2=extent(fp,px); c1=[float(v) for v in wl.all_pix2world(*p1,0)]; c2=[float(v) for v in wl.all_pix2world(*p2,0)]
    yy,xx=np.nonzero(fp); wt=np.clip(fill[fp],0,None); cx,cy=np.average(xx,weights=wt),np.average(yy,weights=wt); cr,cd=[float(v) for v in wl.all_pix2world(cx,cy,0)]; gr,gd=[float(v) for v in wl.all_pix2world(xx.mean(),yy.mean(),0)]
    n=dict(field=k,fwhm=fwhm,nsig=nsig,sigma20=round(sg,3),sigmaS=round(sS,4),zero=round(zero,4),mapmedian=round(m0,4),area_arcmin2=round(area/3600,1),masked_share=round(float((mask&fp).sum()/fp.sum()),3),jet_share=round(float((om&fp).sum()/fp.sum()),3),
      total_filled=round(F,1),total_grown45=round(F1,1),unmasked_only=round(Fun,1),raw_with_compact=round(Fraw,1),wide_only_filled=round(W,1),wide_only_unmasked=round(Wun,1),extent=round(ext,2),end1=c1,end2=c2,centroid=(round(cr,4),round(cd,4)),geomcentre=(round(gr,4),round(gd,4)))
    return n,(S,sS,fp,mask,om,wl,L,zero)
