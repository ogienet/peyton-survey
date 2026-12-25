"""Tables of the wide glows: measurements, the look in older surveys, and all 257 patches that were looked at."""
import os,sys,json; sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, widelist, widelobes, widetest, rlib, gridpic; from scipy import ndimage as nd; from scipy.spatial import ConvexHull; from scipy.spatial.distance import pdist; from concurrent.futures import ProcessPoolExecutor
def jets(o,k=5.):
    """longest extent of the bright source around the home galaxy in the 20 arcsecond map, above k times the noise, in arcminutes"""
    b,g,f,h,px,s=widelobes.clean(o['ra'],o['dec'],o['size']); n=b.shape[0]; base=np.median(b[g]); x,y=[float(np.ravel(v)[0])*3600 for v in gridpic.xy(o['ra'],o['dec'],np.array([o['home'][1]]),np.array([o['home'][2]]))]
    m=nd.gaussian_filter(b-base,.6)>k*s; lab,_=nd.label(m); X=(np.arange(b.shape[1])-(b.shape[1]-1)/2)*-px; Y=(np.arange(n)-(n-1)/2)*px; XX,YY=np.meshgrid(X,Y); d=np.hypot(XX-x,YY-y); near=(d<45)&(lab>0)
    if not near.any(): return np.nan
    l=np.bincount(lab[near]).argmax(); P=np.stack([XX[lab==l],YY[lab==l]],1)/60; H=P[ConvexHull(P).vertices] if len(P)>5 else P; return round(float(pdist(H).max()),1)
def core(o,r=6.):
    """highest value within r arcseconds of the home galaxy in the 6 arcsecond map, and the noise there, mJy per beam"""
    a,h=rlib.cutout(o['home'][1],o['home'][2],2.,'dr3'); a=a*1e3; px=abs(h['CDELT2'])*3600; n=a.shape[0]; y,x=np.mgrid[:n,:a.shape[1]]; d=np.hypot(x-(a.shape[1]-1)/2,y-(n-1)/2)*px; med=np.nanmedian(a); return round(float(np.nanmax(a[d<r])),2),round(float(1.48*np.nanmedian(np.abs(a-med))),2)
def one(o):
    m,_=widelobes.measure(o['ra'],o['dec'],o['size'],o['seeds'],z=o['home'][3],join=o['join']); return o['no'],m,jets(o),core(o)
def main():
    with ProcessPoolExecutor(6) as ex: Q=list(ex.map(one,widelist.WIDE+widelist.KNOWN))
    T=json.load(open('.cache/wide/widetest.json')); O={o['no']:o for o in widelist.WIDE+widelist.KNOWN}; rows=[]
    json.dump([[n,O[n]['home'][0],m] for n,m,_,_ in Q],open('.cache/wide/measured.json','w'))
    PH={35}
    for n,m,j,c in Q:
        o=O[n]; r=dict(number=f'Peyton-R{n}' if isinstance(n,int) else 'known',home_galaxy=o['home'][0],home_ra_deg=round(o['home'][1],6),home_dec_deg=round(o['home'][2],6),redshift=o['home'][3],redshift_kind='photometric' if n in PH else 'spectroscopic',field_ra_deg=o['ra'],field_dec_deg=o['dec'],wide_light_144MHz_mJy=m['flux_144_mJy'],area_arcmin2=m['area_arcmin2'],size_arcmin=m['size_arcmin'],size_kpc=m['size_kpc'],position_angle_deg=m['position_angle'],mean_brightness_uJy_per_20arcsec_beam=m['mean_brightness_uJy_per_beam'],scatter_of_60arcsec_map_uJy_per_beam=m['noise_smoothed_uJy_per_beam'],power_144MHz_W_per_Hz=m['power_144_W_per_Hz'],share_of_outline_under_compact_sources=m['share_masked'],bright_source_size_arcmin=(j if n in (32,33,34,35,'K1') else np.nan),core_6arcsec_mJy_per_beam=c[0],noise_6arcsec_mJy_per_beam=c[1])
        for nm in ('GLEAM','WENSS','NVSS'):
            z=[t for t in T if t['no']==n and t['survey']==nm and 'error' not in t]; k={'GLEAM':'gleam_200MHz','WENSS':'wenss_325MHz','NVSS':'nvss_1400MHz'}[nm]
            if z: z=z[0]; r[k+'_mJy']=z['flux_mJy']; r[k+'_error_mJy']=z['err']; r[k+'_sigma']=z['sigma']; r[k+'_copies_as_high_of_200']=int(z['as_high'])
        r['reported_before']={'K1':'Banfield et al. 2016','K2':'Wagh et al. 2026','K3':'van Weeren et al. 2021'}.get(n,'no'); rows.append(r)
    d=pd.DataFrame(rows); d.to_csv('peyton3/tables/wide_glows.csv',index=False)
    L=pd.read_parquet('.cache/wide/list.parquet').reset_index(drop=True); K=[c for c in L.columns if c!='strong' and c!='strong_sep' and not c.endswith('_sep')]; P=L[K].copy(); P=P.rename(columns=dict(n='rank_by_area')); P.insert(0,'rank_by_area',P.pop('rank_by_area')); P=P.sort_values('rank_by_area').drop(columns=['id']); P=P.rename(columns=dict(b='galactic_latitude_deg',l='galactic_longitude_deg',cluster3822='cluster_in_our_list',wh24='cluster_Wen_Han_2024',galaxy='nearby_galaxy',giant='giant_radio_galaxy',snr='supernova_remnant',ring='known_ring'))
    P['find']=''; key={int(o['key'][1:]):(f"Peyton-R{o['no']}" if isinstance(o['no'],int) else 'reported before us') for o in widelist.WIDE+widelist.KNOWN}
    for a,b in key.items(): P.loc[P.rank_by_area==a,'find']=b
    P.round(4).to_csv('peyton3/tables/widest_patches.csv',index=False); return d,P
if __name__=='__main__':
    d,P=main(); print(d[['number','home_galaxy','wide_light_144MHz_mJy','size_arcmin','size_kpc','bright_source_size_arcmin','core_6arcsec_mJy_per_beam','noise_6arcsec_mJy_per_beam','power_144MHz_W_per_Hz','redshift_kind']].to_string(index=False)); print(P.columns.tolist(),len(P)); print(P[P.find!=''][['rank_by_area','ra_deg','dec_deg','area_arcmin2','find']].to_string(index=False)); print((P.drop(columns=['find']).notna().sum()).to_dict())
