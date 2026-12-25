"""Peyton-R2 in soft X-rays: ROSAT's background maps (from NASA's SkyView) inside the circle against the sky around it, and the same at other places as far from the plane of the Milky Way."""
import sys, os, time, io, urllib.request, urllib.parse, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd; from astropy.io import fits; from astropy.wcs import WCS; from astropy.coordinates import SkyCoord
D = '.cache/uv/'; os.makedirs(D, exist_ok=True)
def ratio(sv, ra, de, size=16., px=160):
    """median brightness within 4.5 degrees of a place over the median between 5 and 7 degrees"""
    f = f'{D}{sv.replace(" ", "_")}_{ra:.2f}_{de:+.2f}.fits'
    if not os.path.exists(f): q = urllib.parse.urlencode(dict(Position=f'{ra:.4f},{de:.4f}', Survey=sv, Coordinates='J2000', Return='FITS', Size=size, Pixels=px, Projection='Zea')); open(f, 'wb').write(urllib.request.urlopen('https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl?'+q, timeout=90).read()); time.sleep(.5)
    h = fits.open(f)[0]; a = np.squeeze(h.data).astype(float); y, x = np.mgrid[0:a.shape[0], 0:a.shape[1]]; r = SkyCoord(ra, de, unit='deg').separation(WCS(h.header).celestial.pixel_to_world(x, y)).deg; g = np.isfinite(a) & (a > 0); i, o = g & (r < 4.5), g & (r > 5) & (r < 7)
    return np.median(a[i])/np.median(a[o]) if i.sum() > .9*(r < 4.5).sum() else np.nan
if __name__ == '__main__':
    S = {'RASS Background 2': '1/4 keV', 'RASS Background 5': '3/4 keV', 'RASS Background 7': '1.5 keV'}; out = []
    for s, e in S.items():
        o = [ratio(s, 99.5, 33.1)]
        for l in (130, 150, 170, 195, 210, 230):
            for b in (11.8, -11.8):
                if b > 0 and abs(l-181.7) < 13: continue
                c = SkyCoord(l, b, unit='deg', frame='galactic').icrs; o.append(ratio(s, c.ra.deg, c.dec.deg))
        c = np.array(o[1:]); c = c[np.isfinite(c)]; out.append(dict(band=s, energy=e, inside_over_around=round(o[0], 3), other_places=len(c), median_there=round(np.median(c), 3), scatter_there=round((np.percentile(c, 84.13)-np.percentile(c, 15.87))/2, 3), lowest=round(c.min(), 3), highest=round(c.max(), 3))); print(out[-1], flush=True)
    pd.DataFrame(out).to_csv('.cache/fix/xray_test.csv', index=False)
