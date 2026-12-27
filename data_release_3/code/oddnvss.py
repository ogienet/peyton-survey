"""The light of the 22 odd shapes at 144 and 1400 MHz, their spectral index, and the errors. Written on December 27, 2026 for version 1.6.
oddmeas.py draws an outline around each shape on LOFAR's map, which has a beam of 20 arcseconds. Up to version 1.5 both surveys were added up inside this outline. But NVSS has a beam of 45 arcseconds: part of the light of a shape falls outside the outline there, and some light of its neighbors falls inside.
So here LOFAR's map is smeared to 45 arcseconds, and both maps are added up in the same area, the outline widened by about 30 arcseconds. The light of other sources, which is everything outside the outline that LOFAR sees above 3 times its noise, is taken out of LOFAR's map before, and off NVSS with a spectral index of -0.7.
Both maps are counted from their middle value outside the circle in which the shape was measured. (Up to version 1.5 LOFAR's light was counted from the middle value of the whole cutout, shape included, which made the widest shapes too faint.)
The rest of the zero level and the errors come from copies: the same area is laid on 1,500 other places of the field, turned and mirrored at random, and measured in the same way. We take the 200 copies whose neighbors send in the most similar amount of light. The middle of their values is taken off, in both surveys, and half the width of the middle 68% is the error.
Below 2.5 sigma in NVSS the spectral index is a limit, from the measured light plus twice its error. With other starts of the random numbers (the first argument) the same six shapes have limits.
It writes odd_shapes_nvss.csv, and odd_shapes_nvss_copies.csv with the 200 copies of each shape."""
import os,sys,csv,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, oddmeas, oddlist, rlib, hips; from scipy import ndimage as nd
SEED=int(sys.argv[1]) if len(sys.argv)>1 else 27; TO=sys.argv[2] if len(sys.argv)>2 else ''
rlib.OFFLINE=False; LN=np.log(1400/144); K=np.exp(-.7*LN); BN=1.1331*45**2; rng=np.random.default_rng(SEED); out=[]; cop=[]
def smear(m,px): k=int(3*45/px); return nd.gaussian_filter(np.pad(m,k),np.sqrt(45.**2-20.**2)/2.3548/px)[k:-k,k:-k]
def others(v,sg,own): return v*(~own)*(nd.gaussian_filter(v,1.)>3*sg)
def nvss(A,D): return hips.sample('NVSS/intensity',5,A,D).astype('f4')*1e3
def rob(v): lo,md,hi=np.percentile(v,[16,50,84]); return float(md),float(hi-lo)/2
def level(z): lo,md=np.nanpercentile(z,[16,50]); return float(md),float(md-lo)
for q in oddlist.ODD:
    ra,dec,R=q['ra'],q['dec'],q['R']; ex=[tuple(e) for e in q['ex']]; o,_,big,x,y,_=oddmeas.measure(ra,dec,R,ex,None,q['seeds'],full=True)
    a,h=rlib.cutout(ra,dec,2*R+3,'dr3-low'); a=a*1e3; _,_,A,D,px=oddmeas.grid(h,a.shape,ra,dec); c=px*px/(1.1331*h.get('BMAJ',20/3600)*h.get('BMIN',20/3600)*3600**2); cn=px*px/BN; f=nvss(A,D); far=np.hypot(x,y)>R; left=np.zeros_like(big)
    for e in ex: X,Y=oddmeas.off(ra,dec,e[0],e[1]); left|=np.hypot(x-X,y-Y)<=e[2]
    base,sg=level(a[far]); v=np.nan_to_num(a-base); area=nd.binary_dilation(big,iterations=int(round(30/px)))&~left; oth=others(v,sg,big); L=float(smear(v-oth,px)[area].sum()*c); nb=float(smear(oth,px)[area].sum()*c*K); N=float(np.nansum((f-np.nanmedian(f[far]))[area])*cn-nb)
    # the copies, in a wide field around the shape. The shape itself and 2 arcminutes around it are left out
    W,hw=rlib.cutout(ra,dec,120 if R>9 else 90,'dr3-low'); xw,yw,Aw,Dw,pw=oddmeas.grid(hw,W.shape,ra,dec); assert abs(pw-px)<.01; W=W*1e3; b0,s0=level(W); V=np.nan_to_num(W-b0); F=nvss(Aw,Dw); ow=others(V,s0,np.zeros(V.shape,bool)); O=smear(ow,px); G=smear(V-ow,px)
    m=min(big.shape); mid=(m-1)//2; ci,cj=np.unravel_index(int(np.argmin(np.hypot(xw,yw))),V.shape); own=np.zeros(V.shape,bool); own[ci-mid:ci-mid+m,cj-mid:cj-mid+m]=nd.binary_dilation(big[:m,:m],iterations=int(round(120/px))); A0,F0=area[:m,:m],far[:m,:m]; val=[]
    for t in range(6000):
        i,j=rng.integers(0,V.shape[0]-m),rng.integers(0,V.shape[1]-m); r=rng.integers(0,4); fl=rng.integers(0,2); T=lambda z: np.rot90(z[:,::-1] if fl else z,r); w=T(A0); w0=T(F0); sl=(slice(i,i+m),slice(j,j+m)); g=F[sl]
        if (own[sl]&w).any() or not np.isfinite(g[w]).all(): continue
        b=float(O[sl][w].sum()*c*K); val.append((float((g-np.nanmedian(g[w0]))[w].sum()*cn),b,float((G[sl]-np.median(V[sl][w0]))[w].sum()*c)))
        if len(val)>=1500: break
    val=np.array(val); s=val[np.argsort(abs(val[:,1]-nb),kind='stable')[:200]]; md,e=rob(s[:,0]-s[:,1]); ml,el=rob(s[:,2]); S=N-md; Lc=L-ml; lim=S<2.5*e; al=np.log((S+2*e if lim else S)/Lc)/LN; ea=None if lim else np.sqrt((e/S)**2+(el/Lc)**2+.1**2)/LN
    for k in s: cop.append(dict(number=q['number'],nvss_mJy=round(k[0],2),from_neighbors_mJy=round(k[1],2),lofar_mJy=round(k[2],2)))
    out.append(dict(number=q['number'],area_arcmin2=round(float(area.sum()*px*px/3600),1),lofar_mJy=round(Lc,1),lofar_error_mJy=round(el,1),nvss_mJy=round(S,1),nvss_error_mJy=round(e,1),nvss_sigma=round(S/e,1),neighbors_taken_off_mJy=round(nb,1),neighbors_at_the_copies_mJy=f"{s[:,1].min():.1f} to {s[:,1].max():.1f}",nvss_zero_level_taken_off_mJy=round(md,1),lofar_zero_level_taken_off_mJy=round(ml,1),index_is_limit=bool(lim),nvss_limit_mJy=round(S+2*e,1) if lim else '',spectral_index=round(float(al),2),spectral_index_error='' if lim else round(float(ea),2),lofar_in_outline_up_to_1_5_mJy=o['S144'])); print(out[-1],flush=True)
for p,T in (('odd_shapes_nvss.csv',out),('odd_shapes_nvss_copies.csv',cop)):
    with open(TO+p,'w',newline='',encoding='utf-8') as t: w=csv.DictWriter(t,list(T[0])); w.writeheader(); w.writerows(T)
