"""The two rows for tables/galactic_plane_surveys.csv: Peyton-R3 and R7 in the Canadian survey at 408 MHz, measured like the other surveys of the plane, with the compact sources taken out. Also what the map gives with other ways to treat the sources, and how much of the rim of Peyton-R4 it covers."""
import sys, os, json, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, healpy as hp, cgps408 as c, cgps408src as cs, cgps408test as T, cgps408joint as J, measure, othertest as ot; from astropy.coordinates import SkyCoord
E=T.excl(); P=pd.read_csv('peyton3/tables/thread_paths.csv'); rows=[]; ways=[]
for n,(k,I) in T.SET.items():
    g=P[P.number==n]; ra,de=g.ra_deg.values,g.dec_deg.values; cen=(float(ra.mean()),float(de.mean())); t=1222*I/(.144**2*400)*1e3; f=408/144
    def test(V,G,mc=.7):
        x,cov=measure.strip(V,G,ra,de,**k); C=ot.chance(V,G,ra,de,E,n=300,reach=6.,mincov=mc,**k)*1e3; m,s=ot.rob(C); return x*1e3,cov,C,m,s
    V,G,info=J.map408(cen); x,cov,C,m,s=test(V,G,.6); w=t*f**-2.1
    rows.append(dict(number=n,survey='Canadian Galactic Plane Survey, 408 MHz',frequency_MHz=408,beam_arcmin=2.8,excess_mK=round(x,1),middle_of_copies=round(m,1),scatter_of_copies=round(s,1),sigma=round((x-m)/s,1),copies=len(C),copies_as_high=int((C>=x).sum()),path_covered=round(float(cov),2),expected_ordinary_low_mK=round(t*f**-3.,1),expected_ordinary_high_mK=round(t*f**-2.5,1),expected_warm_gas_mK=round(w,1),copies_low_enough_to_hide_warm_gas=int((C<=x-w).sum()))); print(rows[-1],{a:round(b,3) for a,b in info.items()},flush=True); np.save(f'.cache/cgps408/copies_{n}.npy',C)
    p,v,W,_=c.disc(cen,8.5); V0,G0,_,_=c.holes(p,v); x0,c0,C0,m0,s0=test(V0,G0); ways.append(dict(number=n,way='sources left in, only bright pixels left out',excess_mK=round(x0,1),sigma=round((x0-m0)/s0,2),copies_as_high=int((C0>=x0).sum()),copies=len(C0),path_covered=round(float(c0),2))); print(ways[-1],flush=True)
    V1,G1,_=J.map408(cen,narrow=1e9); x1,c1,C1,m1,s1=test(V1,G1,.6); ways.append(dict(number=n,way='all listed sources taken out, wide entries of LoTSS too',excess_mK=round(x1,1),sigma=round((x1-m1)/s1,2),copies_as_high=int((C1>=x1).sum()),copies=len(C1),path_covered=round(float(c1),2))); print(ways[-1],flush=True)
pd.DataFrame(rows).to_csv('.cache/cgps408/rows.csv',index=False); pd.DataFrame(ways).to_csv('.cache/cgps408/ways.csv',index=False)
g=P[P.number=='Peyton-R4']; q=SkyCoord(g.ra_deg.values,g.dec_deg.values,unit='deg').galactic; _,w=c.sample('MC0',q.l.deg,q.b.deg); _,G=c.tile('MC0','wght'); print('Peyton-R4: points of the path inside the map',int((w>0).sum()),'of',len(w),'weight there at most',round(float(w.max()),3),'middle of the map',round(float(np.median(G[400:624,400:624])),2))
