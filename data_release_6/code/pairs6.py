"""Do listed giant radio galaxies have two unexplained patches of the glow map beyond their ends and on opposite sides? And how often does chance give such pairs?
Reads the patch list with the known objects near each patch, and the giants of Oei et al. 2023 and Mostert et al. 2024."""
import numpy as np, pandas as pd; from scipy.spatial import cKDTree
def vec(r,d): r,d=np.radians(np.asarray(r,float)),np.radians(np.asarray(d,float)); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
P=pd.read_parquet('.cache/patches_known.parquet'); a=pd.read_parquet('.cache/known/oei23.parquet'); b=pd.read_parquet('.cache/known/mostert24.parquet')
B=pd.DataFrame(dict(ra=b.RAJ2000,dec=b.DEJ2000,L=b.LengthAng)); A=pd.DataFrame(dict(ra=a.RAJ2000,dec=a.DEJ2000,L=a.LengthAng)); q,_=cKDTree(vec(B.ra,B.dec)).query(vec(A.ra,A.dec)); G=pd.concat([B,A[q>np.radians(1/60)]],ignore_index=True); G=G[G.L>=1.5].reset_index(drop=True)
free=(P.wh24=='')&(P.cluster3822=='')&(P.snr=='')&(P.galaxy=='')&(P.strong=='')&(P.ring=='')&(P.b.abs()>7)
def search(ra,dec,L,least):
    """places (row numbers) with a pair: both patches farther out than 0.55 of the giant's length, directions opposite to within 20 degrees, distances within a factor of 2.5"""
    Q=P[free&(P.area_arcmin2>=least)]; T=cKDTree(vec(Q.ra,Q.dec)); qr,qd=np.radians(Q.ra.values),np.radians(Q.dec.values); K=T.query_ball_point(vec(ra,dec),2*np.sin(np.radians(np.clip(4*L,12,45)/60)/2)); r0,d0=np.radians(ra),np.radians(dec); out=[]
    for i,k in enumerate(K):
        if len(k)<2: continue
        rr,dd=qr[k],qd[k]; c=np.sin(d0[i])*np.sin(dd)+np.cos(d0[i])*np.cos(dd)*np.cos(rr-r0[i]); x=np.degrees(np.cos(dd)*np.sin(rr-r0[i])/c)*60; y=np.degrees((np.cos(d0[i])*np.sin(dd)-np.sin(d0[i])*np.cos(dd)*np.cos(rr-r0[i]))/c)*60; s=np.hypot(x,y); pa=np.degrees(np.arctan2(x,y))%360; ok=s>.55*L[i]; s,pa=s[ok],pa[ok]
        if any(abs((pa[m]-pa[j])%360-180)<20 and .4<s[m]/s[j]<2.5 for m in range(len(s)) for j in range(m+1,len(s))): out.append(i)
    return out
def shifted(rng): th=rng.uniform(0,2*np.pi,len(G)); r=rng.uniform(1.,2.5,len(G)); d=np.clip(G.dec.values+r*np.cos(th),-2,89.5); return (G.ra.values+r*np.sin(th)/np.cos(np.radians(d)))%360,d
if __name__=='__main__':
    real=search(G.ra.values,G.dec.values,G.L.values,2.5); rng=np.random.default_rng(5); n=[len(search(*shifted(rng),G.L.values,2.5)) for _ in range(40)]; print(len(G),'giants of 1.5 arcminutes or more;',len(real),'have a pair; shifted skies give',np.mean(n),'on average, from',min(n),'to',max(n)); print(G.iloc[real].round(3).to_string())
