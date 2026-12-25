import sys,os,csv,time,gc,numpy as np,pandas as pd,concurrent.futures as cf; F=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,F+'/../lib')
import gcone
U=[r for r in csv.DictReader(open(F+'/unassoc.csv')) if float(r['a'])<0.13 and abs(float(r["glat"]))>4.0]; U=U[int(sys.argv[1]):] if len(sys.argv)>1 else U; OUT=F+'/'+(sys.argv[2] if len(sys.argv)>2 else 'gaia_vars2.csv'); print(len(U),flush=True)
VS=gcone.Table('Variability/VariSummary'); GS=gcone.Table('GaiaSource')
VC=['source_id','num_selected_g_fov','median_mag_g_fov','std_dev_mag_g_fov','std_dev_over_rms_err_mag_g_fov','range_mag_g_fov','trimmed_range_mag_g_fov','range_mag_bp','range_mag_rp','abbe_mag_g_fov','skewness_mag_g_fov','stetson_mag_g_fov']
GC=['source_id','ra','dec','l','b','phot_g_mean_mag','bp_rp','parallax','parallax_error','pmra','pmdec','ruwe','phot_variable_best_class']
def f(u):
    ra,de,r=float(u['ra']),float(u['dec']),float(u['a'])*1.15; R=gcone.cone_ranges(ra,de,r)
    v=pd.DataFrame(VS.query(R,VC)); 
    if not len(v): return None
    n0=len(v); v=v[(v.num_selected_g_fov>=18)&(v.std_dev_mag_g_fov>.05)&(v.std_dev_over_rms_err_mag_g_fov>2)]
    if not len(v): return None
    g=pd.DataFrame(GS.query(R,GC)); m=v.merge(g,on='source_id'); s=np.hypot(((m.ra-ra+180)%360-180)*np.cos(np.radians(de)),m.dec-de); m=m[s<r].assign(fgl=u['name'],sep=s[s<r]); m['phot_variable_best_class']=[x.decode() if isinstance(x,bytes) else x for x in m.phot_variable_best_class]; return m
t=time.time(); out=[]; bad=0
def g(u):
    for k in range(3):
        try: return f(u)
        except Exception as e: err=e; time.sleep(2)
    return repr(err)[:200]
with cf.ThreadPoolExecutor(10) as ex:
    for k,r in enumerate(ex.map(g,U)):
        if isinstance(r,str): bad+=1; print('ERR',r,flush=True) if bad<8 else None; continue
        if r is not None and len(r): out.append(r)
        if k%50==49: 
            print(k+1,sum(map(len,out)),bad,round(time.time()-t),'s',flush=True); pd.concat(out).to_csv(OUT,index=False)
        if k%200==199:
            with VS.lock: VS.files.clear()
            with GS.lock: GS.files.clear()
            gc.collect()
pd.concat(out).to_csv(OUT,index=False); print('DONE',sum(map(len,out)),'bad',bad,round(time.time()-t),'s',flush=True)
