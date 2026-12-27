"""X-rays at the finds: counts of the ROSAT All-Sky Survey (hard band, 0.5 to 2 keV, from NASA's SkyView) in a circle as wide as the source, against 300 circles of the same size in the same field."""
import os,sys,json,io,urllib.request,urllib.parse; import numpy as np; from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
def get(ra,dec,survey='RASS-Cnt Hard',size=3.,n=240):
    p=f'.cache/r6/rass_{ra:.3f}_{dec:.3f}_{survey[-4:].strip()}.fits'
    if not os.path.exists(p):
        u='https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl?'+urllib.parse.urlencode(dict(Survey=survey,Position=f'{ra:.5f},{dec:.5f}',Size=size,Pixels=n,Return='FITS'))
        for k in range(3):
            try: b=urllib.request.urlopen(u,timeout=90).read(); fits.open(io.BytesIO(b))[0].data.shape; open(p,'wb').write(b); break
            except Exception as e: err=e
        else: raise err
    return fits.open(p)[0].data.astype(float)
def one(f):
    ra,dec=f['mid'] if f['n']!=288 else f['home']; r=max(min(f['size'],12)/2,3.); px=3*60/240
    try: a=get(ra,dec)
    except Exception as e: return dict(no=f['no'],error=repr(e)[:80])
    n=a.shape[0]; yy,xx=np.mgrid[0:n,0:n]; c=(n-1)/2; k=lambda x,y:(np.hypot(xx-x,yy-y)*px<r); S=a[k(c,c)].sum(); rng=np.random.default_rng(f['n']); v=[]
    while len(v)<300:
        x,y=rng.uniform(10,n-10,2)
        if np.hypot(x-c,y-c)*px>2*r+2: v.append(a[k(x,y)].sum())
    v=np.array(v); q=np.percentile(v,[16,50,84]); s=max((q[2]-q[0])/2,1.); return dict(no=f['no'],n=f['n'],radius_arcmin=round(r,1),counts=float(S),median_of_300=float(q[1]),scatter=float(s),sigma=round(float((S-q[1])/s),1),as_high=int((v>=S).sum()))
if __name__=='__main__':
    F=json.load(open('.cache/r6/final6.json'))
    with ThreadPoolExecutor(3) as ex: R=list(ex.map(one,F))
    json.dump(R,open('.cache/r6/xray6.json','w'))
    for r in R: print(r.get('no'),r.get('counts'),r.get('median_of_300'),r.get('sigma'),r.get('as_high'),r.get('error',''))
