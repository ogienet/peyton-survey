"""Peyton Survey, round eleven: older DECam positions of the stars of the field, from NOIRLab's Data Lab (NSC DR2 and DES DR2).
usage: dl11.py BLOCKS.pkl OUT.pkl nsc|des THREADS     (BLOCKS: list of (ra1, ra2, dec1, dec2))"""
import sys,io,time,pickle,urllib.request,urllib.parse,pandas as pd,concurrent.futures as cf
def q(s):
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=s,MAXREC='500000')).encode()
    with urllib.request.urlopen(urllib.request.Request('https://datalab.noirlab.edu/tap/sync',data=d),timeout=280) as h: return h.read().decode('utf8','replace')
def one(b):
    a1,a2,d1,d2=b; w=f"ra BETWEEN {a1:.4f} AND {a2:.4f} AND dec BETWEEN {d1:.4f} AND {d2:.4f}"
    if W=='nsc': s="SELECT id,ra,dec,raerr,decerr,pmra,pmdec,pmraerr,pmdecerr,mjd,deltamjd,ndet,gmag,rmag,imag,zmag,ymag,class_star,fwhm FROM nsc_dr2.object WHERE "+w+" AND ndet>1 AND class_star>0.2"
    else: s="SELECT coadd_object_id,ra,dec,errawin_image_i,errawin_image_z,nepochs_i,mag_auto_g,mag_auto_r,mag_auto_i,mag_auto_z,mag_auto_y,magerr_auto_i,magerr_auto_z,wavg_mag_psf_g,wavg_mag_psf_r,wavg_mag_psf_i,wavg_mag_psf_z,spread_model_i,spreaderr_model_i,spread_model_z,flags_i FROM des_dr2.main WHERE "+w+" AND spread_model_i BETWEEN -0.01 AND 0.012"
    for n in range(3):
        try:
            t=q(s)
            if t[:200].lstrip().startswith('<') or 'ERROR' in t[:200]: raise RuntimeError(t[:200])
            return b,pd.read_csv(io.StringIO(t)),None
        except Exception as e:
            er=repr(e)[:200]; time.sleep(3+4*n)
    return b,None,er
if __name__=='__main__':
    B=pickle.load(open(sys.argv[1],'rb')); W=sys.argv[3]; t0=time.time(); R=[]; F=[]
    with cf.ThreadPoolExecutor(int(sys.argv[4])) as ex:
        for n,(b,d,e) in enumerate(ex.map(one,B)):
            if d is None: F.append((b,e))
            else: R.append(d)
            if n%10==9: print(n+1,'of',len(B),sum(map(len,R)),'rows',round(time.time()-t0),'s',F[-1:] ,flush=True)
    pd.concat(R,ignore_index=True).to_pickle(sys.argv[2]); print('DONE',sum(map(len,R)),'rows, failed',len(F),F[:2],round(time.time()-t0),'s',flush=True)
