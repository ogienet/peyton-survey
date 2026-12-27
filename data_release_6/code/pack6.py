"""Packs the data release: catalog, tables, pictures with captions, figures, programs, README and license."""
import os,sys,json,csv,shutil,glob,re; sys.path[:0]=[os.getcwd(),'peyton6']
import numpy as np, pandas as pd, tables6 as T; from astropy.coordinates import SkyCoord
N,ROMAN=T.N,T.ROMAN; F=T.F; OUT=f'peyton6/Peyton Survey Data Release {N}'
PS1={250,154,71,97,315,166,28,347,180,29,200,391,173,25}; LOFAR='LoTSS DR3, LOFAR surveys collaboration (Shimwell et al. 2026), CC BY-SA 4.0'
NAME={'RACS':'ASKAP (RACS)','GLEAM':'MWA (GLEAM)','WENSS':'WENSS','NVSS':'NVSS'}
PART={25:'LOFAR + NVSS (not the band)',306:'LOFAR + WENSS + NVSS (not the arm)',360:'LOFAR + WENSS + NVSS (not the arc)',315:'LOFAR + NVSS (not the tails)'}          # NVSS shows only the bright part of these
def seen(f):
    if f['n'] in PART: return PART[f['n']]
    if f['n']==111: return 'LOFAR + MWA (GLEAM) + ASKAP (RACS)'
    if f['n']==173: return 'LOFAR + MWA (GLEAM) + ASKAP (RACS)'
    if f['kind']!='wide radio glow': return 'LOFAR + NVSS'
    a=[NAME[o['s']] for o in f['tel'] if o['sig']>=3]; h=[NAME[o['s']] for o in f['tel'] if 2<=o['sig']<3]
    if a: return ' + '.join(['LOFAR']+a)
    return 'LOFAR'+(', hint in '+' and '.join(h) if h else '')
def w(name,rows,cols=None):
    p=f'{OUT}/tables/{name}'; cols=cols or list(rows[0])
    with open(p,'w',newline='',encoding='utf-8') as h: q=csv.DictWriter(h,cols,extrasaction='ignore'); q.writeheader(); q.writerows(rows)
    return len(rows)
def r_(v,k=2): return '' if v is None else round(float(v),k)
def catalog():
    o=[]
    for f in F:
        n=f['n']; s14=al=''
        if f['kind']!='wide radio glow': a,b=T.odd(f); s14=a.replace('\u00b1','+/-').replace('\u2212','-')+' mJy'; al=b.replace('\u00b1','+/-').replace('\u2212','-')
        else:
            q=[x for x in f['tel'] if x['s']=='NVSS']; 
            if q and q[0]['sig']>=3: s14=f"{q[0]['S']} +/- {q[0]['e']} mJy"; al=f"{q[0]['al']:.2f} +/- {np.hypot(q[0]['ea'],.04):.2f}"
        a4=f"{f['S']:,.0f} mJy" if f['kind']!='wide radio glow' else f"{f['glow']:.0f} mJy (wide light alone)"+(f", {f['S']:.0f} mJy in all" if round(f['S'])!=round(f['glow']) else '')
        if n==288: a4='173 mJy (far lobe alone)'
        o.append(dict(number=f['no'],kind=f['kind'],object=f['obj'],constellation=f['const'],ra_deg=f['pos'][0],dec_deg=f['pos'][1],magnitude='',magnitude_band='',when='LoTSS Data Release 3, 2026',what=f['what'],seen_by=seen(f),listed_before=f['listed'],evidence=f['ev'],note=f['note'],first_report=f['first'],first_report_link=f['link'],size=f"{f['size']:.1f} arcmin",redshift=f['z'] or '',size_kpc=int(f['mpc']*100+.5+1e-9)*10 if f['mpc'] else '',radio_144_MHz=a4,radio_1400_MHz=s14,spectral_index=al))
    return o
def main():
    if os.path.exists(OUT): shutil.rmtree(OUT)
    for d in ('paper/source','tables','figures','pictures','code'): os.makedirs(f'{OUT}/{d}')
    c=catalog(); n={}; n[f'peyton_catalog_{N}.csv']=w(f'peyton_catalog_{N}.csv',c)
    W=[]
    for f in F:
        if f['kind']!='wide radio glow': continue
        r=dict(number=f['no'],home_galaxy=f['obj'],home_ra_deg=f['home'][0] if f['home'] else '',home_dec_deg=f['home'][1] if f['home'] else '',redshift=f['z'] or '',redshift_source=f['zs'],middle_ra_deg=f['mid'][0],middle_dec_deg=f['mid'][1],light_144MHz_mJy=f['S'],wide_light_alone_144MHz_mJy=f['glow'],area_arcmin2=f['area'],size_arcmin=f['size'],length_kpc=round(f['mpc']*1000) if f['mpc'] else '',evidence=f['ev'],neighbors_with_spectra=f['near'] or '')
        for k in ('GLEAM','WENSS','RACS','NVSS'):
            q=[x for x in f['tel'] if x['s']==k]; q=q[0] if q else {}
            r.update({f'{k.lower()}_mJy':q.get('S',''),f'{k.lower()}_error_mJy':q.get('e',''),f'{k.lower()}_sigma':q.get('sig',''),f'{k.lower()}_copies_as_high_of_200':q.get('high','')})
        W.append(r)
    n['wide_glows.csv']=w('wide_glows.csv',W)
    n['odd_shapes.csv']=w('odd_shapes.csv',[dict(number=f['no'],home_galaxy=f['obj'],home_ra_deg=f['home'][0] if f['home'] else '',home_dec_deg=f['home'][1] if f['home'] else '',redshift=f['z'] or '',redshift_source=f['zs'],field_ra_deg=f['mid'][0],field_dec_deg=f['mid'][1],light_144MHz_mJy=f['S'],nvss_1400MHz_mJy=f['S14'],nvss_1400MHz_error_mJy=f['e14'],spectral_index=f['alpha'],spectral_index_error=f['ealpha'],nvss_is_limit=bool(f['lim']),area_arcmin2=f['area'],size_arcmin=f['size'],length_kpc=round(f['mpc']*1000) if f['mpc'] else '',neighbors_with_spectra=f['near'] or '',note='The light at 1,400 MHz and the index come from the fit in steep_clouds.csv. The sum over the area is 39.6 +/- 4.7 mJy, but it holds a bright source that lies on it' if f['n']==173 else '') for f in F if f['kind']!='wide radio glow'])
    S=[]
    for f in F:
        for q in T.STEEP.get(f['n'],()):
            r=dict(number=f['no'],part=q['part'],light_144MHz_mJy=q['S'])
            for k,v in (('gleam_200MHz','g'),('wenss_325MHz','w'),('racs_888MHz','r'),('nvss_1400MHz','n')): r[k+'_mJy'],r[k+'_error_mJy']=q[v] if q[v] else ('','')
            r['slope']=q['al'].replace('\u2212','-').replace('\u00b1','+/-'); S.append(r)
    n['steep_clouds.csv']=w('steep_clouds.csv',S)
    C_=json.load(open('.cache/racs_areas.json')); TT={t['n']:t for t in json.load(open('.cache/r6/tasks_racs.json'))}; Q=[]
    for f in F:
        p=(TT[f['n']]['ra'],TT[f['n']]['dec']) if f['n'] in TT else (f['mid'] if f['n']==25 else None)
        if not p: continue
        k=C_.get(f"RACS/low/I {p[0]:.2f} {p[1]:+.2f}") or min((v for q,v in C_.items() if q.startswith('RACS/low/I') and abs(float(q.split()[1])-p[0])<.06 and abs(float(q.split()[2])-p[1])<.06),key=lambda v:0); Q.append(dict(number=f['no'],beam_area_arcsec2=round(k['area'],1),beam_width_arcsec=round(float(np.sqrt(k['area']/1.1331)),1),from_=dict(list='RACS source list',spectra='LoTSS and NVSS')[k['how']],sources=k['n'],error_percent=round(100*k['err'],1)))
    n['racs_calibration.csv']=w('racs_calibration.csv',[{('from' if a=='from_' else a):b for a,b in q.items()} for q in Q]); B2=[dict(telescope='LOFAR',MHz=144,light_mJy=17.0,error_mJy='',sigma='',copies_as_high_of_200='',note='inside the outline of our program'),dict(telescope='LOFAR',MHz=144,light_mJy=23.0,error_mJy='',sigma='',copies_as_high_of_200='',note='inside the outline of Figure 1'),dict(telescope='LOFAR',MHz=144,light_mJy=26.4,error_mJy='',sigma='',copies_as_high_of_200='',note='within 3.5 arcminutes of the middle'),dict(telescope='LOFAR',MHz=144,light_mJy=46,error_mJy=7,sigma='',copies_as_high_of_200='',note='second check')]
    for o in [x for x in json.load(open('.cache/r6/other_b2.json')) if x['no']==9001 and x['survey']!='RACS']+[x for x in json.load(open('.cache/r6/other_b2_racs.json')) if x['no']==9001]: B2.append(dict(telescope=NAME.get(o['survey'],o['survey']),MHz=round(o['MHz']),light_mJy=round(o['flux_mJy'],1),error_mJy=round(o['err'],1),sigma=round(o['sigma'],1),copies_as_high_of_200=int(o['as_high']),note='fit of the light inside the outline of our program'))
    n['northern_patch.csv']=w('northern_patch.csv',sorted(B2,key=lambda q:q['MHz']))
    PARTS2={'Peyton-R65':'steeper than -1.6 (2 sigma)','Peyton-R66':'wide light without the core 834 mJy at 144 MHz and 17 +/- 9 at 1400, steeper than -1.4 (2 sigma)','Peyton-R67':'the two galaxies 74 and 112 mJy at 144 MHz; band 217 mJy, not seen at 1400 MHz, steeper than -1.3 (2 sigma)','Peyton-R68':'patch -0.9; arm about 315 mJy at 144 MHz, not seen at 1400, steeper than -1.45 (2 sigma)','Peyton-R69':'double 775 mJy at 144 MHz, -1.3; arc 180 mJy, not seen at 1400 MHz, steeper than -1.5 (2 sigma)'}
    n['second_check.csv']=w('second_check.csv',[dict(number=f['no'],our_light_144MHz_mJy=f['S'],second_light_144MHz_mJy=f['second']['S'],second_low_mJy=f['second']['lo'],second_high_mJy=f['second']['hi'],our_size_arcmin=f.get('lobe',f['size']),second_size_arcmin=f['second']['size'],second_nvss_1400MHz_mJy=f['second']['nvss'],second_nvss_error_mJy=f['second']['env'],second_spectral_index=f['second']['al'],our_home=f['obj'],second_home=f['second']['home'],second_home_confidence=f['second']['conf'],second_on_parts=PARTS2.get(f['no'],'')) for f in F])
    B=json.load(open('.cache/r5/blind_result.json')); no={f['n']:f['no'] for f in F}; n['blind_check.csv']=w('blind_check.csv',[dict(place=b['place'],what=no.get(b['id'],'left out later') if b['what']=='find' else {'strong':'empty place beside a strong source','empty':'empty place'}.get(b['what'],'empty place'),score_of_100=b['score'],ra_deg=round(b['ra'],4),dec_deg=round(b['dec'],4)) for b in B])
    X=json.load(open('.cache/r6/xray6.json')); n['xray_test.csv']=w('xray_test.csv',[dict(number=x['no'],radius_arcmin=x['radius_arcmin'],rosat_counts=x['counts'],median_of_300_circles=x['median_of_300'],scatter=x['scatter'],sigma=x['sigma'],circles_as_high_of_300=x['as_high']) for x in X])
    G=json.load(open('.cache/r6/finds6.json')); q38=[(float(x[1]),float(x[2]),float(re.search(r'z\s*=\s*([\d.]+)',str(x[3])).group(1))) for x in json.load(open('.cache/r6/b2_1736_spec.json')) if x[1]!='err' and re.search(r'GALAXY.*?z\s*=\s*([\d.]+)',str(x[3]))]; G[0]['group']=[x for x in q38 if np.hypot((x[0]-264.587219)*np.cos(np.radians(37.559399)),x[1]-37.559399)*60<6.16 and abs(x[2]-.1562)<.00386]; assert G[0]['no']=='R38'; g=[dict(number='Peyton-'+f['no'],ra_deg=round(q[0],4),dec_deg=round(q[1],4),redshift=q[2]) for f in G for q in f['group']]; n['neighbors.csv']=w('neighbors.csv',g)
    P=pd.read_parquet('.cache/patches_known.parquet'); P=P[(P.area_arcmin2>=20)&(P.area_arcmin2<50)].sort_values('area_arcmin2',ascending=False).reset_index(drop=True); P['find']=''; 
    for f in F:
        for a,b in ([f['mid']]+([f['home']] if f['home'] and f['n']!=288 else [])):
            s=np.hypot((P.ra-a+180)%360-180*1.,0)*np.cos(np.radians(b)); s=np.hypot(((P.ra-a+180)%360-180)*np.cos(np.radians(b)),P.dec-b)*60; i=int(s.idxmin()); 
            if s[i]<6 and not P.loc[i,'find']: P.loc[i,'find']=f['no']; break
    P=P.rename(columns=dict(ra='ra_deg',dec='dec_deg')).drop(columns=['id','npix']); P.round(4).to_csv(f'{OUT}/tables/patches_20_to_50.csv',index=False); n['patches_20_to_50.csv']=len(P); print('patches with a find',(P.find!='').sum())
    U=pd.read_parquet('.cache/r6/outer_pairs.parquet'); U['key']=U.ra.round(1).astype(str)+' '+U.dec.round(1).astype(str); U=U.sort_values('amin',ascending=False).drop_duplicates('key'); U=U.rename(columns=dict(ra='giant_ra_deg',dec='giant_dec_deg',L='giant_size_arcmin',z='redshift',s1='patch1_distance_arcmin',s2='patch2_distance_arcmin',pa1='patch1_direction_deg',pa2='patch2_direction_deg',a1='patch1_area_arcmin2',a2='patch2_area_arcmin2'))[['giant_ra_deg','giant_dec_deg','giant_size_arcmin','redshift','patch1_distance_arcmin','patch1_direction_deg','patch1_area_arcmin2','patch2_distance_arcmin','patch2_direction_deg','patch2_area_arcmin2']]; U.round(3).to_csv(f'{OUT}/tables/pairs_beside_giants.csv',index=False); n['pairs_beside_giants.csv']=len(U)
    n['known_objects_found_again.csv']=w('known_objects_found_again.csv',[dict(object=a,what=b,first_report=c_,ra_deg=d,dec_deg=e) for a,b,c_,d,e in T.KNOWN])
    A={a['n']:a for a in json.load(open('.cache/r5/master0.json'))}; K=json.load(open('.cache/r6/check6_key.json')); SS={K[r['place']]:r for q in ('wide','shape') for r in csv.DictReader(open(f'.cache/check6/{q}/result.csv'))}; WHY={226:'Two dim patches near NGC 679 that may be two unrelated sources',329:'Ordinary double with round lobes, B2 2117+33',337:'Ordinary one-sided tail of V Zw 012',382:'Ordinary bent double. Its redshift is doubtful behind the dust of Taurus',149:'Ordinary bent tails, listed by Proctor (2016)',530:'Ordinary bent double, listed by Proctor (2016)',177:'Listed bent radio galaxy',253:'Listed bent radio galaxy',355:'Listed bent radio galaxy',348:'Two listed radio galaxies that overlap',512:'Listed bent radio galaxy',240:'Lobe of the giant radio galaxy J175841.29+415638.0 (Oei et al. 2023). The redshift is that of a group of galaxies far behind it (DESI)'}
    n['left_out.csv']=w('left_out.csv',[dict(object=A[k]['home'] or 'none known',ra_deg=A[k]['ra'],dec_deg=A[k]['dec'],why=v,light_144MHz_mJy=A[k]['S'],size_arcmin=A[k]['las'],redshift=.112 if k==240 else A[k]['z'] or '',second_light_144MHz_mJy=SS[k]['flux144_mJy'],second_size_arcmin=SS[k]['size_arcmin']) for k,v in WHY.items()])
    cap=[]
    for f in F:
        shutil.copyfile(f"pics6/{f['n']}.jpg",f"{OUT}/pictures/{f['no']}.jpg"); k=SkyCoord(f['pos'][0],f['pos'][1],unit='deg'); h=k.ra.hms; d=k.dec.dms; ps=f"{int(h.h):02d}h {int(h.m):02d}m {int(h.s):02d}s, {'+' if k.dec.deg>=0 else '\u2212'}{abs(int(d.d)):02d}\u00b0 {abs(int(d.m)):02d}\u2032"
        cap.append(dict(picture=f['no']+'.jpg',number=f['no'],group={'wide radio glow':'wide glow','odd radio galaxy':'odd shape','steep radio cloud':'steep cloud'}[f['kind']],title=f['title'],text=f['cap'],constellation=f['const'],position=ps,evidence=f['ev'],seen_by=seen(f),size=f"{f['size']:.1f} arcminutes",redshift=f['z'] or '',length=f"{f['mpc']*3.26156:.1f} million light-years long" if f['mpc'] else '',likely_home=f['obj'] if f['home'] or f['n']==111 else '',first_report=f['first'],first_report_link=f['link'],radio_light=LOFAR,visible_light='behind it: Pan-STARRS1 Surveys, color by CDS' if f['n'] in PS1 else 'behind it: Legacy Surveys / D. Lang (Perimeter Institute), CC BY 4.0'))
    with open(f'{OUT}/pictures/captions.csv','w',newline='',encoding='utf-8') as h: q=csv.DictWriter(h,list(cap[0])); q.writeheader(); q.writerows(cap)
    for a,b in (('fig1_b2','Figure 1 far lobe'),('fig2_wide','Figure 2 wide glows'),('fig3_shapes','Figure 3 odd shapes'),('fig4_homes','Figure 4 home galaxies'),('fig5_spectra','Figure 5 steep spectra')): shutil.copyfile(f'peyton6/figures/{a}.jpg',f'{OUT}/figures/{b}.jpg')
    CODE=['wide2.py','wide2test.py','remeas.py','bigview.py','oddmeas.py','oddfig.py','shapepics.py','pics6.py','rlib.py','hips.py','gridpic.py','look.py','widetest.py','widelobes.py','racs.py','r4spec.py','sv.py','known.py','ned.py']+[f'peyton6/{x}.py' for x in ('list6','final6','racsbeam','arms6','tables6','figs7','pics7','rosat6','pairs6','paperscan','pack6','readme6')]
    for c_ in CODE: shutil.copyfile(c_,f'{OUT}/code/{os.path.basename(c_)}')
    shutil.copyfile('.cache/check6/wide/second_check_wide.py',f'{OUT}/code/second_check_wide.py'); shutil.copyfile('.cache/check6/shape/second_check_shape.py',f'{OUT}/code/second_check_shape.py')
    shutil.copyfile('peyton6/paper/source/paper.md',f'{OUT}/paper/source/paper.md'); shutil.copyfile('peyton6/paper/source/make_pdf.py',f'{OUT}/paper/source/make_pdf.py'); shutil.copyfile(f'peyton6/paper/Peyton Survey Data Release {N} paper.pdf',f'{OUT}/paper/Peyton Survey Data Release {N} paper.pdf')
    json.dump(n,open('.cache/r6/rows6.json','w')); import readme6; open('peyton6/README.md','w',encoding='utf-8').write(readme6.readme(n)); open('peyton6/LICENSE.txt','w',encoding='utf-8').write(readme6.LICENSE)
    for x in ('README.md','LICENSE.txt'):
        if os.path.exists(f'peyton6/{x}'): shutil.copyfile(f'peyton6/{x}',f'{OUT}/{x}')
    json.dump(n,open('.cache/r6/rows6.json','w')); print(n); print('files',sum(len(x[2]) for x in os.walk(OUT)),'MB',round(sum(os.path.getsize(os.path.join(a,z)) for a,_,c__ in os.walk(OUT) for z in c__)/1e6,1))
if __name__=='__main__': main()
