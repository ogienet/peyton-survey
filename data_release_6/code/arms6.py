"""Spectra of the arms, arcs and tails of the steep clouds alone. LOFAR's 20 arcsecond map is split into the bright part and the rest of the source, each part is smeared to the beam of another survey, and both are fitted to its map at once, together with LOFAR's other sources and a constant. The errors are the scatter of the same fit with the two parts laid on 200 other places."""
import os,sys,json,warnings; warnings.filterwarnings('ignore'); sys.path[:0]=[os.getcwd(),'peyton6']
import numpy as np, oddmeas, hips, racs, gridpic, racsbeam; from scipy import ndimage as nd
# the bright part: ellipses with middle (east, north), half axes and angle in arcminutes and degrees, from the field's middle
PART={25:[(-1.3,2.45,1.0,1.0,0),(-2.6,-1.35,.95,.95,0),(-1.75,-3.05,1.0,.9,0)],306:[(-.45,-.55,1.35,1.35,0)],360:[(-1.2,.05,1.75,1.0,-20)],315:[(-1.95,2.1,1.55,.75,80)]}
SV={'GLEAM':(hips,'GLEAM',None,200.,None,30.),'WENSS':(hips,'WENSS',5,325.,54.,14.),'RACS':(racs,'RACS/low/I',8,887.5,None,5.),'NVSS':(hips,'NVSS/intensity',5,1400.,45.,14.)}
T={t['n']:t for t in json.load(open('.cache/r4/list.json'))+json.load(open('.cache/r4/six.json'))}
def fit(n,nm,ncopy=200):
    t=T[n]; mod,sv,order,nu,bm,px=SV[nm]; o,v,big,x,y,sg=oddmeas.measure(t['ra'],t['dec'],t['R'],[tuple(e) for e in t['ex']],None,[tuple(s) for s in t['seeds']],full=True)
    pl=abs(np.median(np.diff(y[:,y.shape[1]//2])))*60; bl=1.1331*400.; v=np.nan_to_num(v)
    m1=np.zeros(big.shape,bool)
    for ex,ey,a,b,th in PART[n]: c,s=np.cos(np.radians(th)),np.sin(np.radians(th)); u=(x-ex)*s+(y-ey)*c; w=(x-ex)*c-(y-ey)*s; m1|=(u/a)**2+(w/b)**2<=1
    for e in t['ex']: ex,ey=oddmeas.off(t['ra'],t['dec'],e[0],e[1]); big&=np.hypot(x-ex,y-ey)>e[2]
    W=30.; N=int(W*60/px)//2*2+1; _,_,A,D=gridpic.radec(t['ra'],t['dec'],N,px); X,Y=[np.asarray(q)*60 for q in gridpic.xy(t['ra'],t['dec'],A,D)]
    f=mod.sample(sv,order,A,D).astype(float)*1e3
    if nm=='RACS': ba=racsbeam.best(t['ra'],t['dec'])['area']; fx=fy=np.sqrt(ba/1.1331)
    else: fx,fy=bm,(bm/np.sin(np.radians(t['dec'])) if nm=='WENSS' else bm); ba=1.1331*fx*fy
    fin=np.isfinite(f); f=np.nan_to_num(f)*px*px/ba; sx=np.sign(X[0,-1]-X[0,0]); sy=np.sign(Y[-1,0]-Y[0,0])
    def dep(w): S=np.zeros((N,N)); k=w!=0; I=np.round(sx*x[k]*60/px+N//2).astype(int); J=np.round(sy*y[k]*60/px+N//2).astype(int); q=(I>=0)&(I<N)&(J>=0)&(J<N); np.add.at(S,(J[q],I[q]),(w[k]*pl*pl/bl)[q]); g=2.3548*px; return nd.gaussian_filter(S,(np.sqrt(max(fy*fy-400,1.))/g,np.sqrt(max(fx*fx-400,1.))/g))
    other=(~big)&(nd.gaussian_filter(v,1)>4*sg); C1,C2,C3=dep(v*(big&m1)),dep(v*(big&~m1)),dep(v*nd.binary_dilation(other,iterations=1)*(~big)); S1,S2=[float((v*(q)).sum()*pl*pl/bl) for q in (big&m1,big&~m1)]
    r=np.hypot(X,Y); ok=fin&(r<t['R']+1.0); G=np.stack([C1[ok],C2[ok],C3[ok],np.ones(ok.sum())],1); a=np.linalg.lstsq(G,f[ok],rcond=None)[0]
    # copies on empty places: the whole model moved, fitted to the map less the bright sources found in it
    far=fin&(r>t['R']+1.5); bg=np.median(f[far]); s=1.48*np.median(np.abs(f[far]-bg)); q=np.clip(f-bg,-5*s,5*s); rng=np.random.default_rng(5); H=[]; c=N//2; tr=0
    while len(H)<ncopy and tr<20000:
        tr+=1; dx,dy=rng.integers(-c+int(t['R']*30/px),c-int(t['R']*30/px)+1,2)
        if np.hypot(dx,dy)*px/60<1.6*t['R']: continue
        k=rng.integers(4); P=[nd.shift(np.rot90(z,k),(dy,dx),order=1) for z in (C1,C2)]; w=(P[0]+P[1])>.02*(C1+C2).max()
        if (w&fin).sum()<.9*((C1+C2)>.02*(C1+C2).max()).sum(): continue
        w=nd.binary_dilation(w,iterations=2)&fin&(r>t['R']*.8); g=np.stack([P[0][w],P[1][w],np.ones(w.sum())],1); H.append(np.linalg.lstsq(g,q[w],rcond=None)[0][:2])
    H=np.array(H); e=1.48*np.median(np.abs(H-np.median(H,0)),0) if len(H)>30 else np.array([np.nan]*2); res=[]
    for S,ai,ei in ((S1,a[0],e[0]),(S2,a[1],e[1])): L=np.log(nu/144); al=np.log(ai)/L if ai>0 else np.nan; res.append(dict(S144=round(S,1),S=round(float(ai*S),1),e=round(float(ei*S),1),slope=round(float(al),2),slope_err=round(float(np.hypot(ei/max(ai,1e-9),.1)/abs(L)),2),steeper_than=round(float(np.log(max(ai,0)+2*ei)/L),2)))
    return dict(n=n,survey=nm,MHz=nu,bright=res[0],rest=res[1],copies=len(H),beam=[round(float(fx)),round(float(fy))],noise=round(float(s*ba/px/px),2))
if __name__=='__main__':
    out=[]
    for n,L in ((306,('WENSS','NVSS')),(360,('WENSS','NVSS')),(315,('WENSS','NVSS')),(25,('RACS','NVSS'))):
        for nm in L:
            try: z=fit(n,nm)
            except Exception as e: import traceback; z=dict(n=n,survey=nm,error=traceback.format_exc()[-300:])
            out.append(z); print(z)
    json.dump(out,open('.cache/r6/arms.json','w'))
