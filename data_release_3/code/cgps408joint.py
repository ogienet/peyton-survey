"""Peyton-R3 and R7 at 408 MHz: map408() makes the map that counts, with its compact sources taken out. Run on its own, this measures both shells together with the other two sharp maps that owe nothing to LOFAR: Westerbork (WENSS, 325 MHz) and the Canadian survey at 1,420 MHz, all on the same copies.
Compact sources (NVSS, and LoTSS where it lists something narrower than 40 arcseconds) are taken out of the 408 MHz map. Wider entries of LoTSS stay in, because they can be pieces of the find itself."""
import sys, os, json, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, healpy as hp, cgps408 as c, cgps408src as cs, cgps408test as T, measure, othertest as ot, planesurveys as ps, othersky; from scipy.spatial import cKDTree
def map408(cen,rad=8.5,narrow=40.,hot=6.,cut=5.,hole=2.8):
    p,v,W,u=c.disc(cen,rad); S=cs.sources(cen,rad+.2); S=S[(S.s408>1.5)&~((S.how==2)&(S['size']>narrow))]; m=cs.model(p,S,3.2); ok=np.isfinite(v)&(m<60); h=lambda x:x-pd.Series(np.where(ok,x,np.nan)).groupby(p>>8).transform('median').values; a=float(np.nansum((h(v)*h(m))[ok])/np.nansum((h(m)**2)[ok])); V,G,s,lost,good=T.clean(p,v,a*m,hot,cut,hole); return V,G,dict(scale=a,left_out=lost,scatter=s,sources=len(S),covered=float(np.isfinite(v).mean()))
if __name__=='__main__':
    E=T.excl(); P=pd.read_csv('peyton3/tables/thread_paths.csv'); out=[]
    for n,(k,I) in T.SET.items():
        g=P[P.number==n]; ra,de=g.ra_deg.values,g.dec_deg.values; cen=(float(ra.mean()),float(de.mean())); t=1222*I/(.144**2*400); V4,G4,info=map408(cen); V1,G1=ps.load('IRAP/ov-gso_P_CGPS_CONT',4,cen,8.5,5.,1.3); wv,ww,a,b,_=othersky.grab('WENSS',5,cen,8.5); print(n,{x:(round(y,3) if isinstance(y,float) else y) for x,y in info.items()},'Westerbork tiles',a,'of',b,flush=True)
        M=[(wv,ww,325.,None),(V4,G4,408.,None),(V1,G1,1420.,None)]; bw=54*54/np.sin(np.radians(de.mean())); cv=1222/(.325**2*bw)*1e3; pred=np.array([t*(f/144)**-2.7 for f in (325.,408.,1420.)]); lo=np.array([t*(f/144)**-3. for f in (325.,408.,1420.)]); hi=np.array([t*(f/144)**-2.5 for f in (325.,408.,1420.)]); warm=np.array([t*(f/144)**-2.1 for f in (325.,408.,1420.)]); un=np.array([cv,1.,1.])
        real=np.array([measure.strip(V,W,ra,de,**k) for V,W,*_ in M]); x=real[:,0]*un; rng=np.random.default_rng(8); C=[]; tr=0
        while len(C)<600 and tr<20000:
            tr+=1; a1,b1=rng.uniform(-6,6,2)
            if np.hypot(a1,b1)<.8: continue
            q=measure.move(ra,de,a1,b1,rng.uniform(-180,180))
            if ot.hit(*q,E)>.04: continue
            r=[measure.strip(V,W,*q,**k) for V,W,*_ in M]
            if all(np.isfinite(v_) and c_>.6 for v_,c_ in r): C.append([v_ for v_,c_ in r])
        C=np.array(C)*un; q=np.percentile(C,[15.87,50,84.13],axis=0); s=(q[2]-q[0])/2; z=(x-q[1])/s; Z=(C-q[1])/s; print('  copies',len(C),'of',tr); print('  correlation of the copies (Westerbork, 408, 1,420):',pd.DataFrame(C).corr('spearman').round(2).values.tolist())
        for lab,i in (('Westerbork 325',0),('Canadian 408',1),('Canadian 1420',2)): r=dict(number=n,survey=lab,excess_K=float(x[i]),middle=float(q[1][i]),scatter=float(s[i]),sigma=float(z[i]),as_high=int((C[:,i]>=x[i]).sum()),copies=len(C),covered=float(real[i,1]),ordinary=(float(lo[i]),float(hi[i])),warm=float(warm[i]),low_enough_for_warm=int((C[:,i]<=x[i]-warm[i]).sum())); out.append(r); print('  ',{a:(round(b,4) if isinstance(b,float) else b) for a,b in r.items() if a not in('number','ordinary')},'ordinary %.3f to %.3f'%r['ordinary'],flush=True)
        for lab,J in (('both Canadian maps',[1,2]),('all three',[0,1,2])):
            Cv=np.cov(Z[:,J].clip(-4,4).T); u=(pred/s)[J]; w=np.linalg.solve(Cv,u); A=(z[J]@w)/(u@w); AC=(Z[:,J]@w)/(u@w); sg=(np.percentile(AC,84.13)-np.percentile(AC,15.87))/2; r=dict(number=n,together=lab,share_of_expected=float(A),scatter=float(sg),sigma=float((A-np.median(AC))/sg),as_high=int((AC>=A).sum()),copies=len(C)); out.append(r); print('   together, as a share of what LOFAR predicts for a slope of -2.7:',lab,{a:(round(b,3) if isinstance(b,float) else b) for a,b in r.items() if a not in('number','together')},flush=True)
    json.dump(out,open('.cache/cgps408/joint.json','w'))
