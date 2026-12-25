"""Repeats every LOFAR path test: the 300 copies of the paper (seed 1) where they were not kept, and 1,500 more copies (seeds 11 to 15) for the main paths."""
import sys, os, json, time, warnings; warnings.filterwarnings('ignore'); os.environ['OMP_NUM_THREADS']='1'; sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, multiprocessing as mp, measure, othertest as ot
snr=pd.read_parquet('.cache/known/snr_kernel.parquet'); hii=pd.read_parquet('.cache/known/hii_kernel.parquet')
E=ot.excl(snr,hii,[(62.5,54.2,1.3),(26.5,65.0,.9),(350.87,58.81,2.5),(299.87,40.73,3.),(83.63,22.01,2.),(187.7,12.39,2.),(31.4,64.83,.8),(54.13,45.0,1.)])
def job(a):
    n,p,ra,de,k,reach,seed=a; v,c=measure.strip(measure.V,measure.W,ra,de,**k); C=ot.chance(measure.V,measure.W,ra,de,E,n=300,reach=reach,seed=seed,**k); return n,p,seed,float(v*1e3),(C*1e3).round(3).tolist()
def circle(ra0,de0,r,a,b,n=80):
    t=np.radians(np.linspace(a,b,n)); r=np.radians(r); d0=np.radians(de0); d=np.arcsin(np.sin(d0)*np.cos(r)+np.cos(d0)*np.sin(r)*np.cos(t)); l=np.radians(ra0)+np.arctan2(np.sin(t)*np.sin(r)*np.cos(d0),np.cos(r)-np.sin(d0)*np.sin(d)); return np.degrees(l)%360,np.degrees(d)
if __name__=='__main__':
    P=pd.read_csv('peyton3/tables/thread_paths.csv'); W0=dict(wc=.08,ws=(.3,.6)); K={'Peyton-R3':dict(wc=.07,ws=(.18,.45)),'Peyton-R7':dict(wc=.045,ws=(.11,.24))}; J=[]
    S=json.load(open('.cache/silk_south.json')); a=P[(P.number=='Peyton-R1')&(P.path=='drawn on the oxygen light')]; s=S['south, bright strand']; J.append(('Peyton-R1','north and south together',np.r_[a.ra_deg.values,s['ra']],np.r_[a.dec_deg.values,s['dec']],W0,6.,1))
    J.append(('Peyton-R1','southern half, bright strand, drawn on the oxygen light',np.array(s['ra']),np.array(s['dec']),W0,6.,1)); s=S['south, eastern strand']; J.append(('Peyton-R1','southern half, eastern strand, drawn on the oxygen light',np.array(s['ra']),np.array(s['dec']),W0,6.,1))
    for lab,(x,y) in {'circle of 4.95 degrees around 99.5 +33.1, position angles -20 to 100':(-20,100),'same circle, position angles 78 to 102, beyond the end of the drawn path':(78,102),'same circle, position angles 102 to 142':(102,142),'same circle, position angles -130 to -30':(-130,-30)}.items(): J.append(('Peyton-R2',lab,*circle(99.5,33.1,4.95,x,y,n=max(40,int((y-x)*1.2))),W0,6.,1))
    for (n,p),g in P.groupby(['number','path']):
        if 'circle' in p or 'southern' in p: continue
        for s in range(11,16): J.append((n,p,g.ra_deg.values,g.dec_deg.values,K.get(n,W0),{'Peyton-R1':6.,'Peyton-R2':6.}.get(n,4.5),s))
    R=[]; t0=time.time()
    with mp.get_context('fork').Pool(8) as pool:
        for r in pool.imap_unordered(job,J): R.append(r); json.dump(R,open('.cache/fix/more_copies.json','w')); print(r[0],r[1][:34],'seed',r[2],'value %.1f'%r[3],'as high',sum(x>=r[3] for x in r[4]),'of',len(r[4]),round(time.time()-t0),'s',flush=True)
