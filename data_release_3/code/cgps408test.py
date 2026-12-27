"""Peyton-R3 and R7 at 408 MHz, first test with the compact sources taken out, wide entries of LoTSS too: the whole path, its four parts and the profile across it. The numbers that count come from cgps408final.py, which leaves the wide entries in. Its clean() and SET serve the other programs."""
import sys, os, json, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, healpy as hp, cgps408 as c, cgps408src as cs, measure, othertest as ot, planesurveys as ps, ridge; from scipy.spatial import cKDTree
SET={'Peyton-R3':(dict(wc=.07,ws=(.18,.45)),.0879),'Peyton-R7':(dict(wc=.045,ws=(.11,.24)),.1775)}
def excl():
    snr=pd.read_parquet('.cache/known/snr_kernel.parquet'); hii=pd.read_parquet('.cache/known/hii_kernel.parquet'); return ot.excl(snr,hii,[(62.5,54.2,1.3),(26.5,65.0,.9),(350.87,58.81,2.5),(299.87,40.73,3.),(83.63,22.01,2.),(187.7,12.39,2.),(31.4,64.83,.8),(54.13,45.0,1.)])
def clean(p,v,m,hot=6.,cut=5.,hole=2.8):
    """map minus source model; what lies within hole arcminutes of a bright source (model above hot kelvins) or of a pixel cut times the scatter off its surroundings, up or down, is left out"""
    ok=np.isfinite(v); r=v-m; U=np.stack(hp.pix2vec(4096,p,nest=True),-1); med=pd.Series(np.where(ok,r,np.nan)).groupby(p>>8).transform('median').values; q=r-med; s=1.48*np.nanmedian(np.abs(q[ok])); bad=ok&((m>hot)|(np.abs(q)>cut*s)); near=np.isfinite(cKDTree(U[bad]).query(U,distance_upper_bound=2*np.sin(np.radians(hole/60)/2))[0]); g=ok&~near; return c.Arr(p,np.where(g,r,0)),c.Arr(p,g.astype(float)),float(s),float(near[ok].mean()),g
def parts(ra,de,n): i=np.array_split(np.arange(len(ra)),n); return [(ra[j[0]:j[-1]+2],de[j[0]:j[-1]+2]) for j in i]
if __name__=='__main__':
    E=excl(); P=pd.read_csv('peyton3/tables/thread_paths.csv'); out=dict(rows=[],copies={},profile={})
    for n,(k,I144) in SET.items():
        g=P[P.number==n]; ra,de=g.ra_deg.values,g.dec_deg.values; cen=(float(ra.mean()),float(de.mean())); t=1222*I144/(.144**2*400); f=408/144; p,v,W,u=c.disc(cen,8.5); S=cs.sources(cen,8.7); m=cs.model(p,S[S.s408>1.5],3.2)
        ok=np.isfinite(v)&(m<60); h=lambda x:x-pd.Series(np.where(ok,x,np.nan)).groupby(p>>8).transform('median').values; a=float(np.nansum((h(v)*h(m))[ok])/np.nansum((h(m)**2)[ok])); V,G,s,lost,good=clean(p,v,a*m); np.savez_compressed(f'.cache/cgps408/{n}_sub.npz',p=p,v=v.astype(np.float32),m=(a*m).astype(np.float32),w=W.astype(np.float32),good=good)
        M=c.Arr(p,np.where(good,a*m,0)); src=measure.strip(M,G,ra,de,**k)[0]; x,cov=measure.strip(V,G,ra,de,**k); C=ot.chance(V,G,ra,de,E,n=300,reach=6.,mincov=.7,**k); mid,sg=ot.rob(C)
        r=dict(number=n,scale=round(a,3),left_out=round(lost,3),scatter_K=round(s,2),excess_K=round(float(x),3),middle=round(float(mid),3),scatter=round(float(sg),3),sigma=round(float((x-mid)/sg),2),copies=len(C),as_high=int((C>=x).sum()),covered=round(float(cov),2),model_sources_on_path_K=round(float(src),3),ordinary_K=(round(t*f**-3.,2),round(t*f**-2.5,2)),warm_gas_K=round(t*f**-2.1,2),low_enough_for_warm=int((C<=x-t*f**-2.1).sum())); print(r,flush=True); out['rows'].append(r); out['copies'][n]=C.tolist()
        for np_ in (4,):
            for i,(a1,d1) in enumerate(parts(ra,de,np_)):
                x1,c1=measure.strip(V,G,a1,d1,**k); C1=ot.chance(V,G,a1,d1,E,n=200,reach=6.,mincov=.6,seed=11+i,**k); m1,s1=ot.rob(C1); q=dict(number=n,part=i+1,ra=round(float(a1.mean()),2),dec=round(float(d1.mean()),2),excess_K=round(float(x1),2),sigma=round(float((x1-m1)/s1),2),as_high=int((C1>=x1).sum()),copies=len(C1),covered=round(float(c1),2)); print('   ',q,flush=True); out['rows'].append(q)
        P1=np.linspace(-.3,.3,13) if n=='Peyton-R7' else np.linspace(-.5,.5,13); pp,off,_=ridge.profile(None,None,ra,de,P1[-1]+.02); w=np.asarray(G[pp],float); vv=np.asarray(V[pp],float); L=np.asarray(measure.W[pp],float); lv=np.asarray(measure.V[pp],float); pr=[]
        for a0,b0 in zip(P1[:-1],P1[1:]): z=(off>=a0)&(off<b0); pr.append((round(float((a0+b0)/2),3),round(float(vv[z].sum()/max(w[z].sum(),1)),2),round(float(lv[z].sum()/max(L[z].sum(),1)*1e3),1),int(w[z].sum())))
        out['profile'][n]=pr; print('    across the path: offset, K at 408, microjansky at 144, pixels',pr,flush=True)
    json.dump(out,open('.cache/cgps408/second.json','w'))
