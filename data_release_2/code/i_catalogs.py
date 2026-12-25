# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); D=os.environ.get('PEYTON_WORK','working_data')+'/euclid'; os.makedirs(D,exist_ok=True); import numpy as np,hats
z=np.load(D+'/ids.npz'); t=time.time()
def g(n,cols,out):
    if os.path.exists(D+'/'+out): return
    r=hats.rows_for(n,z['ids'],z['ra'],z['dec'],cols,nt=10); r.to_pickle(D+'/'+out); print(n,len(r),round(time.time()-t),flush=True)
g('mer_catalogue_wide_survey',['object_id','ra','dec','flux_detection_total','fluxerr_detection_total','flux_vis_4fwhm_aper','flux_y_templfit','flux_j_templfit','flux_h_templfit','flux_vis_to_h_templfit','flux_vis_to_y_templfit','flux_g_ext_decam_templfit','flux_r_ext_decam_templfit','flux_i_ext_decam_templfit','flux_z_ext_decam_templfit','segmentation_area','semimajor_axis','ellipticity','kron_radius','gal_ebv','spurious_flag','det_quality_flag','vis_det','fwhm','mumax_minus_mag'],'cat_mer.pkl')
g('phz_physical_parameters_wide',['object_id','phz_pp_median_redshift','phz_pp_median_stellarmass','phz_pp_68_stellarmass','phz_pp_median_sfr','phz_pp_68_sfr','phz_pp_median_mr','phz_pp_median_mu'],'cat_pp.pkl')
g('spectro_z_spe_galaxy_candidates_wide_survey',['object_id','spe_rank','spe_z','spe_z_err','spe_z_prob','spe_z_rel','spe_cont_snr'],'cat_spe.pkl')
print('DONE',round(time.time()-t),flush=True)
