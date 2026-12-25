"""Pictures from NASA's SkyView."""
import urllib.request, urllib.parse, io, os, numpy as np, time
from astropy.io import fits
C='.cache/sv/'
def get(survey,ra,dec,size,n=300,tries=2):
    os.makedirs(C,exist_ok=True); p=f"{C}{survey.replace(' ','_').replace('/','_')}_{ra:.3f}_{dec:.3f}_{size:.2f}_{n}.fits"
    if os.path.exists(p): d=open(p,'rb').read()
    else:
        u='https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl?'+urllib.parse.urlencode(dict(Position=f'{ra},{dec}',Survey=survey,Coordinates='J2000',Projection='Tan',Pixels=n,Size=size,Return='FITS',Sampler='LI'))
        for k in range(tries):
            try: d=urllib.request.urlopen(u,timeout=120).read(); break
            except Exception as e: d=b''; err=repr(e)[:100]; time.sleep(3)
        if d[:6]!=b'SIMPLE': return None
        open(p,'wb').write(d)
    try: return np.squeeze(fits.open(io.BytesIO(d))[0].data).astype('f4')
    except Exception: return None
