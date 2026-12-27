"""Measures the 22 odd shapes: radio light at 144 and 1400 MHz over the same area, size on the sky, spectral index.
Where NVSS shows less than twice its error, the limit is the measured value plus twice the error.
Since version 1.6 only the outline and the size are used from here. The light at 1400 MHz that this program gives is too low, because the outline is drawn on a sharper map than that of NVSS, and that at 144 MHz is too low for wide shapes, because it is counted from the middle value of the whole cutout. oddnvss.py measures both."""
import numpy as np, json, os, sys; sys.path.insert(0, os.getcwd())
import rlib, hips, gridpic; from scipy import ndimage as nd; from scipy.spatial import ConvexHull; from scipy.spatial.distance import pdist
from astropy.wcs import WCS; from astropy.cosmology import FlatLambdaCDM
rlib.OFFLINE = False; COS = FlatLambdaCDM(70, .3)
def grid(h, shape, ra, dec):
    w = WCS(h).celestial; yy, xx = np.mgrid[0:shape[0], 0:shape[1]]; A, D = w.all_pix2world(xx, yy, 0); x, y = gridpic.xy(ra, dec, A, D); x = np.asarray(x)*60; y = np.asarray(y)*60
    return (-x if np.nanmean(x[:, :3]) < 0 else x), y, A, D, abs(h.get('CDELT2', 0) or w.wcs.cdelt[1])*3600
def off(ra0, dec0, ra, dec): return ((ra-ra0+180) % 360-180)*np.cos(np.radians(dec0))*60, (dec-dec0)*60
def measure(ra, dec, R, ex=(), z=None, seeds=None, cut=1.65, minarea=None, full=False):
    """R: radius in arcmin that is measured; ex: circles (ra, dec, arcmin) around unrelated sources; seeds: keep only patches that hold one of these points (ra, dec)"""
    a, h = rlib.cutout(ra, dec, 2*R+3, 'dr3-low'); x, y, A, D, px = grid(h, a.shape, ra, dec); beam = 1.1331*h.get('BMAJ', 20/3600)*h.get('BMIN', 20/3600)*3600**2; a = a*1e3; q = np.nanpercentile(a, [16, 50]); sg = q[1]-q[0]; v = a-q[1]; r = np.hypot(x, y); keep = r < R
    for e in ex: X, Y = off(ra, dec, e[0], e[1]); keep &= np.hypot(x-X, y-Y) > e[2]
    m = (nd.gaussian_filter(np.nan_to_num(v), 1.) > cut*sg) & keep; lab, n = nd.label(m); size = nd.sum(m, lab, range(1, n+1))*px*px; ok = size > (minarea or (900 if R < 5 else 2500))
    if seeds is not None:
        hit = set(); 
        for s in seeds: X, Y = off(ra, dec, s[0], s[1]); hit |= set(np.unique(lab[np.hypot(x-X, y-Y) < .35]))
        ok &= np.isin(np.arange(1, n+1), list(hit))
    big = np.isin(lab, 1+np.flatnonzero(ok)); S = np.nansum(v[big])*px*px/beam; pts = np.stack([x[big], y[big]], 1); hull = pts[ConvexHull(pts).vertices]; las = pdist(hull).max()
    f = hips.sample('NVSS/intensity', 5, A, D).astype(float)*1e3; g = np.isfinite(f); bgn = np.nanmedian(f[(r > R) & g]); sn = np.nanpercentile(f[g], 50)-np.nanpercentile(f[g], 16); Sn = np.nansum((f-bgn)[big & g])*px*px/2294.5; en = sn*np.sqrt(big.sum()*px*px/2294.5)*1.3
    lim = Sn < 2*en; top = Sn+2*en; al = np.log((top if lim else Sn)/S)/np.log(1400/144); o = dict(ra=ra, dec=dec, noise=round(float(sg), 3), S144=round(float(S), 1), area=round(float(big.sum()*px*px/3600), 2), las=round(float(las), 2), S1400=round(float(Sn), 1), e1400=round(float(en), 1), alpha=round(float(al), 2), limit=bool(lim), S1400_limit=round(float(top), 1) if lim else None, sb=round(float(np.nanmedian(v[big])), 2))
    if z: o.update(z=z, kpc=round(float(las*COS.kpc_proper_per_arcmin(z).value)))
    return (o, v, big, x, y, sg) if full else o
if __name__ == '__main__':
    import oddlist; out = []
    for o in oddlist.ODD: m = measure(o['ra'], o['dec'], o['R'], [tuple(e) for e in o['ex']], o['host'][2] if o['host'] else None, o['seeds']); m.update(key=o['key'], number=o['number'], label=o['label']); out.append(m); print(m, flush=True)
    json.dump(out, open('.cache/odd_meas3.json', 'w'))
