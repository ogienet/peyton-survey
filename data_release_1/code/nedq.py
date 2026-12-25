
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import *
import numpy as np
def ned(ra,dec,rad=3.5):
    q=f"SELECT prefname,ra,dec,prefphytype,z,n_crosref,n_notes,n_class,n_images FROM objdir WHERE CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',{ra},{dec},{rad/3600}))=1"
    R=rows(tap('https://ned.ipac.caltech.edu/tap',q,timeout=60)); o=[]
    for r in R:
        s=np.hypot((float(r['ra'])-ra)*np.cos(np.radians(dec)),float(r['dec'])-dec)*3600; o.append((round(float(s),1),r['prefname'],r['prefphytype'],r['z'],int(r['n_crosref'] or 0),int(r['n_notes'] or 0),int(r['n_class'] or 0)))
    return sorted(o)
