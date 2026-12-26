"""Dips of Peyton-2 (TYC 5360-1167-1, TIC 317603510) in the pictures of the TESS satellite.

Usage: python peyton2_tess_dips.py <folder>
The folder holds the TESScut answers (one zip each, 9 x 9 pixels, made at mast.stsci.edu/tesscut):
  tess_p2_s<sector>.zip            the star
  tess_nb_<Gaia DR4 id>_s<sector>.zip   the two comparison stars
Writes peyton2_tess_hourly.csv (hourly light) and peyton2_tess_dips.csv (one row for each dip).
Needs numpy, scipy, astropy and pandas.
"""
import io, sys, zipfile
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.time import Time
from scipy import ndimage as ndi
from scipy.optimize import least_squares

SECTORS = (6, 33, 87, 98, 107, 108, 109, 110)
NEIGHBORS = ('2995571944717889536', '2995577446572518272')   # steady in every sector, 8 and 2.4 arcminutes away


def load(f):
    """Times (BJD), pictures and quality flags from one TESScut zip, without empty frames."""
    z = zipfile.ZipFile(f); d = fits.open(io.BytesIO(z.read(z.namelist()[0])))[1].data
    F = d['FLUX'].astype('f8'); t = d['TIME'] + 2457000.0; q = d['QUALITY']
    k = np.isfinite(t) & (np.nansum(F, axis=(1, 2)) != 0)
    return t[k], F[k], q[k]


def light(t, F, q):
    """Light in the pixels around the star. A plane through the 28 darkest pixels is taken off each picture."""
    med = np.nanmedian(F[q == 0], axis=0); ny, nx = med.shape; Y, X = np.mgrid[:ny, :nx]
    dark = med <= np.sort(med.ravel())[27]
    A = np.c_[np.ones(dark.sum()), X[dark] - 4, Y[dark] - 4]; c = F[:, dark] @ np.linalg.pinv(A).T
    D = F - (c[:, 0, None, None] + c[:, 1, None, None] * (X - 4) + c[:, 2, None, None] * (Y - 4))
    m = np.nanmedian(D[q == 0], axis=0); ap = m > .12 * m[3:6, 3:6].max(); lab, _ = ndi.label(ap); ap = lab == lab[4, 4]
    f = D[:, ap].sum(axis=1); k = (q == 0) & np.isfinite(f)
    return t[k], f[k] / np.percentile(f[k], 70), c[k, 0], D[k], ap


def hourly(t, f, w=1 / 24):
    j = np.floor(t / w); out = []
    for u in np.unique(j):
        k = j == u
        if k.sum() >= max(2, .4 * w / np.median(np.diff(t))): out.append((t[k].mean(), np.median(f[k]), 1.253 * np.std(f[k]) / np.sqrt(k.sum())))
    return np.array(out)


def comet(p, t):      # sudden start (half of a Gaussian), slow end (an exponential)
    a, t0, s, g, b0, b1 = p; x = t - t0
    return (b0 + b1 * x) * (1 - a * np.where(x < 0, np.exp(-x**2 / (2 * s * s)), np.exp(-np.maximum(x, 0) / g)))


def bell(p, t):       # the same on both sides
    a, t0, s, b0, b1 = p; x = t - t0
    return (b0 + b1 * x) * (1 - a * np.exp(-x**2 / (2 * s * s)))


def fit(fun, starts, t, f, e, lo, hi):
    best = None
    for p0 in starts:
        r = least_squares(lambda p: (fun(p, t) - f) / e, np.clip(p0, np.array(lo) + 1e-9, np.array(hi) - 1e-9), bounds=(lo, hi), x_scale=np.maximum(np.abs(p0), 1e-3))
        if best is None or r.cost < best.cost: best = r
    return best


def main(folder):
    rows = []; frames = {}
    for s in SECTORS:
        w = 1 / 12 if s == 6 else 1 / 24
        t, f, sky, D, ap = light(*load(f'{folder}/tess_p2_s{s}.zip')); h = hourly(t, f, w); hs = hourly(t, sky, w); frames[s] = (t, D, ap)
        nb = []
        for i in NEIGHBORS:
            a = light(*load(f'{folder}/tess_nb_{i}_s{s}.zip')); g = hourly(a[0], a[1], w); nb.append(np.interp(h[:, 0], g[:, 0], ndi.median_filter(g[:, 1], 7)))
        nb = np.array(nb)
        rows.append(pd.DataFrame(dict(sector=s, bjd=h[:, 0], utc=[Time(x, format='jd', scale='tdb').utc.iso[:16] for x in h[:, 0]], light=h[:, 1], error=h[:, 2], neighbor_1=nb[0], neighbor_2=nb[1], sky=np.interp(h[:, 0], hs[:, 0], hs[:, 1]))))
    L = pd.concat(rows, ignore_index=True)
    c = (L.neighbor_1 + L.neighbor_2) / 2; L['light'] = L.light / c
    for s, x in L.groupby('sector'): L.loc[x.index, 'light'] = x.light / np.percentile(x.light, 80)      # 1 = the brighter fifth of each sector
    return L, frames


if __name__ == '__main__':
    L, frames = main(sys.argv[1]); L.round(6).to_csv('peyton2_tess_hourly.csv', index=False); print(L.groupby('sector').light.describe().round(4))
