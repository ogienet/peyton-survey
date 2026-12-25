"""Reads the 21 cm line of neutral hydrogen (HI4PI, beam 16.2 arcminutes) around a place, for a range of velocities, from the HiPS cube at the CDS. The maps of each velocity are read onto HEALPix cells."""
import sys, os, io, gzip, time, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.getcwd())
import numpy as np, healpy as hp, hips, rlib; from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
def cube(ra0,de0,rad,vmin,vmax,order=0,nside=256,out=None):
    p=hp.query_disc(nside,hp.ang2vec(ra0,de0,lonlat=True),np.radians(rad),nest=True); ra,de=hp.pix2ang(nside,p,nest=True,lonlat=True); b=9; q=hp.ang2pix(2**(order+b),ra,de,nest=True,lonlat=True); t=q>>(2*b); r,c=rlib.rowcol(q&(4**b-1),b); T=np.unique(t); F=[k for k in range(945) if vmin<=(k+1-471.921630003202)*1.28821496912415<=vmax]; V=np.array([(k+1-471.921630003202)*1.28821496912415 for k in F]); print('tiles',T,'velocities',len(F),flush=True)
    def one(k):
        o=np.full(len(p),np.nan,np.float32)
        for n in T:
            d=hips.get(f'{hips.BASE}HI4PI/C_HI4PI_HI/Norder{order}/Dir0/Npix{n}'+(f'_{k}' if k else '')+'.fits')
            if d: d=gzip.decompress(d) if d[:2]==b'\\x1f\\x8b' else d; a=np.asarray(fits.open(io.BytesIO(d),ignore_missing_end=True)[0].data,np.float32); m=t==n; o[m]=a[r[m],c[m]]
        return o
    A=[]; t0=time.time()
    with ThreadPoolExecutor(6) as ex:
        for i,o in enumerate(ex.map(one,F)):
            A.append(o)
            if i%40==0: print(i,round(time.time()-t0),'s',flush=True)
    A=np.stack(A); np.savez_compressed(out,p=p,ra=ra,dec=de,v=V,T=A); print(A.shape,np.isfinite(A).mean(),out,flush=True)
if __name__=='__main__': cube(99.5,33.1,12.,-165.,165.,0,1024,'.cache/hi_arc1024.npz')
