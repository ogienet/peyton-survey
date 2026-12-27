"""Two tables behind the section of the paper on Peyton-R38: how long the source is on maps with more and less smoothing, and the galaxies with DESI spectra in the far lobe and in the northern patch.
Written on December 27, 2026 for version 1.1 of the data release. It needs wide2.py and its helpers (gridpic.py asks for coarse.py, which is in Data Release 3)."""
import os,sys,csv,json,re,urllib.request,urllib.parse,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, wide2, gridpic; from scipy import ndimage as nd; from scipy.spatial import ConvexHull; from scipy.spatial.distance import pdist; from astropy.cosmology import FlatLambdaCDM
CORE,LOBE,PATCH=(264.587219,37.559399),(264.6205,37.3697),(264.610,37.858); KPC=FlatLambdaCDM(70,.3).kpc_proper_per_arcmin(.1562).value
OWN=[CORE,(264.5866,37.5985),(264.5866,37.6170),(264.5866,37.6280),(264.5890,37.5220),(264.5900,37.5130)]      # the pieces of the inner double stay in the map, all other compact sources are cut out
def span(x,y): p=np.c_[x,y]; return pdist(p[ConvexHull(p).vertices]).max()
def lengths():
    """outlines at three times the scatter, in arcminutes north of the core"""
    out=[]
    for fw in (60.,45.,30.,20.):
        _,(l,S,z,fp,mask,X,Y)=wide2.wide(CORE[0],CORE[1],17.,OWN,seeds=[CORE,LOBE],fwhm=fw); lab,_=nd.label(S>3*z)
        def at(p,r): x,y=gridpic.xy(CORE[0],CORE[1],*p); return np.isin(lab,[i for i in np.unique(lab[np.hypot(X-float(x)*60,Y-float(y)*60)<r]) if i])
        a=at(CORE,.8); b=at(LOBE,2.)&(Y<-5); w=a|b
        out.append(dict(map='20 arcseconds, smoothed',smoothing_arcsec=int(fw),double_north=round(Y[a].max(),2),double_south=round(Y[a].min(),2),double_length=round(span(X[a],Y[a]),2),cloud_north=round(Y[b].max(),2),cloud_south=round(Y[b].min(),2),cloud_length=round(span(X[b],Y[b]),2),whole_length=round(span(X[w],Y[w]),2),whole_kpc=round(span(X[w],Y[w])*KPC)))
    L,h=wide2.cut(CORE[0],CORE[1]+.01,11.,'dr3'); q,X,Y,_,_=wide2.resamp(np.nan_to_num(L)*1e3,h,CORE[0],CORE[1]+.01,10.,1.5); m,s=wide2.rob(q); Y=Y+.6; lab,_=nd.label(q-m>3*s); a=lab==lab[np.hypot(X,Y)<.1].max()
    out.append(dict(map='6 arcseconds',smoothing_arcsec=0,double_north=round(Y[a].max(),2),double_south=round(Y[a].min(),2),double_length=round(span(X[a],Y[a]),2))); return out
def galaxies():
    """DESI DR1 through the viewer of the Legacy Surveys: all galaxies within 5 arcminutes of the middle of the far lobe, and those at redshift 0.132 to 0.139 within 7 arcminutes of the brightest spot of the northern patch"""
    u='https://www.legacysurvey.org/viewer/desi-spec-dr1/1/cat.json?'+urllib.parse.urlencode(dict(ralo=264.35,rahi=264.90,declo=37.20,dechi=37.98)); d=json.load(urllib.request.urlopen(u,timeout=60)); out=[]
    for (a,b),n in zip(d['rd'],d['name']):
        m=re.match(r'GALAXY.*?z = ([\d.\-]+)',n)
        if not m: continue
        z=float(m[1])
        for place,(r,e),lim,lo,hi in (('far lobe',LOBE,5.,-1,99),('northern patch',PATCH,7.,.132,.139)):
            s=60*np.hypot((a-r)*np.cos(np.radians(e)),b-e)
            if s<lim and lo<z<hi: out.append(dict(place=place,ra_deg=round(a,5),dec_deg=round(b,5),redshift=z,redshift_has_a_warning='ZWARN' in n,distance_arcmin=round(float(s),2)))
    return sorted(out,key=lambda x:(x['place'],x['distance_arcmin']))
def write(p,L):
    K=list(L[0])
    with open(p,'w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,K); w.writeheader(); w.writerows(L)
    print(p,len(L))
if __name__=='__main__': write('far_lobe_lengths.csv',lengths()); write('far_lobe_galaxies.csv',galaxies())
