
"""older brightness records for one position: Pan-STARRS (2010-14), PTF (2009-17), Catalina (2005-13)"""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import *; import numpy as np
def ps1(ra,dec):
    o=getj(f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json?ra={ra}&dec={dec}&radius=0.0008&nDetections.gt=4&columns=[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag]',timeout=120)
    if not o['data']: return None,[]
    b=max(o['data'],key=lambda r:r[3]); d=getj(f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detections.json?objID={b[0]}&columns=[obsTime,filterID,psfFlux,psfFluxErr,infoFlag,psfQfPerfect]&pagesize=5000',timeout=180)
    out=[(r[0],'grizy'[int(r[1])-1],-2.5*np.log10(r[2])+8.90,1.0857*r[3]/r[2]) for r in d['data'] if r[2] and r[2]>0 and (r[5] or 0)>.9]
    return b,sorted(out)
def ptf(ra,dec):
    t=get(f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=ptf_lightcurves&spatial=cone&radius=2&radunits=arcsec&objstr={ra}+{dec}&outfmt=1&selcols=obsmjd,mag_autocorr,magerr_auto,fid,goodflag",timeout=150,tries=2).decode(); L=[l for l in t.split('\n') if l and l[0] not in '|\\']
    return [l.split()[:9] for l in L]
def crts(ra,dec):
    return get(f'http://nunuku.caltech.edu/cgi-bin/getcssconedb_release_img.cgi?RA={ra}&Dec={dec}&Rad=0.05&DB=photcat&OUT=csv&SHORT=short&PLOT=plot',timeout=60,tries=1).decode(errors='replace')
