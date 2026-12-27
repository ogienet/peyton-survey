"""How much of a source's light NVSS puts outside an area that was drawn on LOFAR's 20 arcsecond map. oddmeas.py adds up both surveys inside that area and does not correct for this.
LOFAR's picture of the source is smeared to the 45 arcseconds of NVSS, and the share that stays inside is counted. The index would be flatter by ln(1/share)/ln(1400/144).
Written on December 27, 2026 for version 1.1. The areas are drawn again here without the circles around unrelated sources, so they differ a little from those of the table."""
import os,sys,csv,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, oddmeas; from scipy import ndimage as nd
def share(ra,dec,R,seeds,ex=()):
    o,v,big,x,y,sg=oddmeas.measure(ra,dec,R,list(ex),None,seeds,full=True); p=abs(np.median(np.diff(y[:,y.shape[1]//2])))*60; q=int(3*45/p)
    m=np.pad(np.nan_to_num(v)*big,q); b=np.pad(big,q); c=nd.gaussian_filter(m,np.sqrt(45.**2-20.**2)/2.3548/p); return float(c[b].sum()/c.sum())
if __name__=='__main__':
    T=list(csv.DictReader(open(sys.argv[1],encoding='utf-8'))); out=[]          # tables/odd_shapes.csv
    for r in T:
        f=(float(r['field_ra_deg']),float(r['field_dec_deg'])); h=(float(r['home_ra_deg']),float(r['home_dec_deg'])) if r['home_ra_deg'] else f
        s=share(*f,max(4.5,float(r['size_arcmin'])/2+1.5),[h]); out.append(dict(number=r['number'],share_inside=round(s,2),index_flatter_by=round(float(-np.log(s)/np.log(1400/144)),2))); print(out[-1],flush=True)
    with open('nvss_outside_outline.csv','w',newline='',encoding='utf-8') as h: w=csv.DictWriter(h,list(out[0])); w.writeheader(); w.writerows(out)
