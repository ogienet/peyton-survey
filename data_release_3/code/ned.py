"""Lookups in NED around a position."""
import urllib.request, urllib.parse, io, pandas as pd, numpy as np, time
def ned(ra,dec,rad_arcmin=3,types=None):
    q=f"SELECT prefname,prefphytype,ra,dec,z,zflag,n_crosref FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',{ra:.5f},{dec:.5f},{rad_arcmin/60:.5f}))=1"
    u='https://ned.ipac.caltech.edu/tap/sync?'+urllib.parse.urlencode(dict(QUERY=q,LANG='ADQL',REQUEST='doQuery',FORMAT='csv'))
    for k in range(3):
        try: t=urllib.request.urlopen(u,timeout=60).read().decode(); break
        except Exception as e: t=repr(e); time.sleep(2)
    try: d=pd.read_csv(io.StringIO(t))
    except Exception: return t[:300]
    if 'ra' not in d: return t[:300]
    d['sep']=np.hypot((d.ra-ra)*np.cos(np.radians(dec)),d.dec-dec)*60; d=d.sort_values('sep'); return d if types is None else d[d.prefphytype.isin(types)]
