"""phys8.py IN.pkl OUT.pkl : stellar masses (phz_physical_parameters_wide) and spectra (spectro_z_spe_galaxy_candidates_wide) of Euclid entries; IN = table with object_id, ra, dec"""
import os,sys,time,pickle,numpy as np,pandas as pd
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_2','code')); import hats
I=pd.read_pickle(sys.argv[1]); t=time.time(); out={}
for name,cols in (('phz_physical_parameters_wide',['object_id','phz_pp_median_redshift','phz_pp_median_stellarmass','phz_pp_68_stellarmass','phz_pp_median_sfr','phz_pp_median_mh','phz_pp_median_mr','phys_param_flags','quality_flag','imf']),
                  ('spectro_z_spe_galaxy_candidates_wide',['object_id','spe_rank','spe_z','spe_z_err','spe_z_prob','spe_z_rel','spe_cont_snr'])):
    try: out[name]=hats.rows_for(name,I.object_id.values,I.ra.values,I.dec.values,cols,nt=8); print(name,len(out[name]),round(time.time()-t),'s',flush=True)
    except Exception as e: print(name,'ERR',repr(e)[:300],flush=True)
    pickle.dump(out,open(sys.argv[2],'wb'))
print('done',round(time.time()-t),'s')
