# Run it from the survey folder. PEYTON_WORK is the folder with the working data, PEYTON_SURVEY the one with the lists.
import os
import os, numpy as np, pandas as pd
B=os.environ.get('PEYTON_WORK','working_data')+'/second_check/'
D=os.environ.get('PEYTON_SURVEY','.')+'/data/'
RA_A,DE_A=253.64525501074914,-1.228385546889605
def sun_vec(jd):
    """geocentric equatorial (J2000-ish) vector of the Sun in AU, low-precision Almanac formula, precessed to J2000 (0.01 deg)"""
    n=np.asarray(jd,float)-2451545.0
    L=np.radians((280.460+0.9856474*n)%360); g=np.radians((357.528+0.9856003*n)%360)
    lam=L+np.radians(1.915*np.sin(g)+0.020*np.sin(2*g))
    lam=lam-np.radians(3.82394e-5*n)      # precess longitude back to J2000
    R=1.00014-0.01671*np.cos(g)-0.00014*np.cos(2*g)
    eps=np.radians(23.4393)
    return R*np.cos(lam), R*np.cos(eps)*np.sin(lam), R*np.sin(eps)*np.sin(lam)
def parfac(jd,ra,de,scale=1.0):
    """parallax displacement (E,N) for unit parallax: P = -(observer position, heliocentric)_perp ; observer = -sun*scale. """
    x,y,z=sun_vec(jd); X,Y,Z=-x*scale,-y*scale,-z*scale   # observer heliocentric
    a,d=np.radians(ra),np.radians(de)
    E=-(-X*np.sin(a)+Y*np.cos(a))
    N=-(-X*np.cos(a)*np.sin(d)-Y*np.sin(a)*np.sin(d)+Z*np.cos(d))
    return E,N
def arr(s):
    if not isinstance(s,str): return np.full(10,np.nan)
    return np.array([np.nan if x.strip() in('NaN','null','') else float(x) for x in s.strip('()').split(',')])
def barr(s):
    if not isinstance(s,str): return np.zeros(10,bool)
    return np.array([x.strip()=='true' for x in s.strip('()').split(',')])
def load_ast(mode='used',clip=4.0):
    """per-transit along-scan positions. mode 'used': CCDs flagged used_by_agis_al; 'af': all AF CCDs with sigma clip"""
    p=pd.read_csv(D+'peyton1_positions.csv'); out=[]
    for i,r in p.iterrows():
        al=arr(r.centroid_pos_al)
        if not np.isfinite(al).any(): continue
        Ti=np.array([int(x) for x in r.obs_time_tcb.strip('()').split(',')],dtype=float)/86400e9+2455197.5
        e=arr(r.centroid_pos_error_al); psi=arr(r.scan_pos_angle); u=barr(r.used_by_agis_al); col=arr(r.colour_factor_al)
        af=np.arange(10)>0
        ok=np.isfinite(al)&np.isfinite(e)&af
        if mode=='used': ok&=u
        if ok.sum()==0: continue
        # robust clip within the transit
        m=np.median(al[ok]); s=max(1.4826*np.median(abs(al[ok]-m)),np.median(e[ok]))
        good=ok&(abs(al-m)<clip*s)
        w=1/e[good]**2; v=(w*al[good]).sum()/w.sum()
        ef=w.sum()**-.5; n=good.sum()
        sc=np.sqrt(((al[good]-v)**2*w).sum()/max(n-1,1))   # reduced chi of CCDs
        out.append((r.transit_id,np.mean(Ti[good]),r.obs_time_bary_corr/86400e9,np.mean(psi[good]),r.parallax_factor_al,v,ef,n,ok.sum(),sc,u.sum(),r.zeta))
    t=pd.DataFrame(out,columns=['tid','jd','bary','psi','pf','w','ef','n','nok','rchi','nused','zeta']).sort_values('jd').reset_index(drop=True)
    return t
def load_phot():
    d=pd.read_csv(B+'two_stars.csv'); a=d[d.number=='Peyton-1']; o={}
    for (s,b,c),q in a.groupby(['survey','band','camera'],dropna=False):
        q=q.sort_values('julian_date'); v=q.value.values; e=q.error.values
        if s!='Gaia DR4':
            f=10**(-0.4*(v-np.median(v))); e=f*e*np.log(10)/2.5; v=f
        else:
            m=np.median(v); v=v/m; e=e/m
        name={'Gaia DR4':'G_','ASAS-SN':'SN_','ZTF':'ZTF_','NEOWISE':'WISE_'}[s]+(b if s!='ASAS-SN' else str(c))
        o[name]=(q.julian_date.values,v,e)
    return o
def Amag(u2):
    u=np.sqrt(u2); return (u2+2)/(u*np.sqrt(u2+4))
