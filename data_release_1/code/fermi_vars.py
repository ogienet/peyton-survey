import sys,os,csv,time,concurrent.futures as cf; F=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,F+'/../lib')
from gaia import *
U=[r for r in csv.DictReader(open(F+'/unassoc.csv')) if float(r['a'])<0.13 and abs(float(r['glat']))>2.5]; print(len(U),flush=True)
C="""g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.phot_variable_best_class, v.num_selected_g_fov, v.median_mag_g_fov, v.range_mag_g_fov, v.std_dev_mag_g_fov, v.std_dev_over_rms_err_mag_g_fov, v.trimmed_range_mag_g_fov, v.range_mag_bp, v.range_mag_rp, v.stetson_mag_g_fov, v.abbe_mag_g_fov, v.skewness_mag_g_fov, v.pearson_mag_g_rp, v.in_vari_short_timescale, v.in_vari_eclipsing_binary, v.in_vari_compact_companion"""
out=F+'/gaia_vars.csv'; done=set()
if os.path.exists(F+'/vars_done.txt'): done=set(open(F+'/vars_done.txt').read().split('\n'))
def f(u):
    q=f"""SELECT {C} FROM gaiadr4.gaia_source AS g JOIN gaiadr4.vari_summary AS v ON v.source_id=g.source_id WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{u['ra']},{u['dec']},{float(u['a'])*1.15:.5f})) AND v.num_selected_g_fov>=18 AND v.std_dev_mag_g_fov>0.05 AND v.std_dev_over_rms_err_mag_g_fov>2"""
    return u['name'],sync(q,tries=8,timeout=200)
t=time.time(); n=0; first=not os.path.exists(out)
with cf.ThreadPoolExecutor(6) as ex, open(out,'a') as o, open(F+'/vars_done.txt','a') as dn:
    for k,fu in enumerate(cf.as_completed([ex.submit(f,u) for u in U if u['name'] not in done])):
        try: nm,r=fu.result()
        except Exception as e: print('ERR',str(e)[:150],flush=True); continue
        L=r.strip().split('\n')
        if first: o.write('fgl,'+L[0]+'\n'); first=False
        for l in L[1:]: o.write(nm+','+l+'\n'); n+=1
        dn.write(nm+'\n')
        if k%50==0: print(k,n,round(time.time()-t),'s',flush=True); o.flush(); dn.flush()
print('DONE',n,round(time.time()-t),'s',flush=True)
