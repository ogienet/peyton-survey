"""Peyton Survey: redshifts of galaxies from the spectra of Euclid's red grism (Data Release 1).

A spectrum has 531 bins of 13.4 angstroms from 11,900 angstroms on. We take off the smooth light, slide a line of three widths
along the rest, and ask at every redshift how well the strong lines of a galaxy, in their fixed ratios, explain what is left."""
import numpy as np
from scipy.ndimage import median_filter

# groups of lines that come from the same kind of atom, wavelengths in vacuum (angstroms) and strengths relative to the first
GROUPS = {
    'S3': [(9533.2, 1.0), (9071.1, 1 / 2.47)],                             # doubly ionized sulfur, fixed by atomic physics
    'Pa': [(12821.6, 1.0), (10941.2, .555), (10052.1, .34)],               # hydrogen, Paschen beta, gamma, delta (case B)
    'He': [(10833.3, 1.0)],                                                # helium
    'Ha': [(6564.6, 1.0), (6585.3, .35)],                                  # hydrogen alpha with ionized nitrogen
    'S2': [(6718.3, .55), (6732.7, .45)],                                  # ionized sulfur
    'O3': [(5008.24, 1.0), (4960.3, 1 / 2.98)],                            # doubly ionized oxygen
    'Hb': [(4862.7, 1.0)],
}
WIDTHS = (1.0, 1.8, 3.0)                                                   # standard deviation of a line, in bins
ZG = np.arange(0.0, 2.6001, 0.0005)
G = list(GROUPS)


def clean(sp):
    """residual, weight, smooth light; bad bins get no weight"""
    w, s, v, m, q, n = [np.asarray(x) for x in sp[:6]]
    ok = np.isfinite(s) & np.isfinite(v) & (v > 0) & ((m & 1) == 0) & (n >= 2) & (w > 12050) & (w < 18900)
    if ok.sum() < 150:
        return None
    x = np.where(ok, s, np.nan)
    f = np.interp(w, w[ok], s[ok])
    c = median_filter(f, 41, mode='nearest')
    for _ in range(3):                                                     # leave out lines from the smooth light
        r = f - c; sd = 1.4826 * np.median(np.abs(r[ok] - np.median(r[ok]))); g = np.where(np.abs(r) > 2.5 * sd, c, f); c = median_filter(g, 41, mode='nearest')
        k = np.exp(-.5 * (np.arange(-15, 16) / 6.) ** 2); k /= k.sum(); c = np.convolve(np.pad(c, 15, mode='edge'), k, 'valid')
    r = np.where(ok, f - c, 0.0); W = np.where(ok, 1 / np.where(v > 0, v, 1), 0.0)
    t = (r * np.sqrt(W))[ok]; fac = max(1.4826 * np.median(np.abs(t - np.median(t))), 1.0)   # the quoted noise can be too small
    return w, r, W / fac ** 2, c, ok, fac


def curves(w, r, W):
    """for each width: numerator and denominator of the best strength of a single line at every wavelength"""
    out = []
    for s in WIDTHS:
        h = int(5 * s) + 2; x = np.arange(-h, h + 1); g = np.exp(-.5 * (x / s) ** 2)
        a, b = np.convolve(r * W, g[::-1], 'same'), np.convolve(W, (g * g)[::-1], 'same'); q = b > .3 * np.median(b[b > 0]) if (b > 0).any() else b > 0
        t = (a / np.sqrt(np.maximum(b, 1e-30)))[q]; u = max(1.4826 * np.median(np.abs(t - np.median(t))), 1.0) if q.sum() > 50 else 1.0   # wiggles as wide as a line count as noise
        out.append((a / u ** 2, b / u ** 2))
    return out


def score(w, r, W, z=ZG):
    """best sum of squared signal-to-noise over the groups, for every redshift and width"""
    C = curves(w, r, W); best = None
    lo, hi = w[W > 0].min() + 20, w[W > 0].max() - 20
    for iw, (cn, cd) in enumerate(C):
        S = []
        for k in G:
            num = np.zeros(len(z)); den = np.zeros(len(z))
            for l0, a in GROUPS[k]:
                l = l0 * (1 + z); q = (l > lo) & (l < hi)
                num += np.where(q, a * np.interp(l, w, cn), 0); den += np.where(q, a * a * np.interp(l, w, cd), 0)
            S.append(np.where(den > 0, num / np.sqrt(np.maximum(den, 1e-30)), 0))
        S = np.array(S); tot = (np.maximum(S, 0) ** 2).sum(0)
        if best is None: best = (tot.copy(), S.copy(), np.full(len(z), iw))
        else:
            g = tot > best[0]; best[0][g] = tot[g]; best[1][:, g] = S[:, g]; best[2][g] = iw
    return best


def lines(w, r, W, z, iw):
    """signal-to-noise and strength of every single line at one redshift"""
    cn, cd = curves(w, r, W)[iw]; lo, hi = w[W > 0].min() + 20, w[W > 0].max() - 20; out = {}
    for k in G:
        for l0, a in GROUPS[k]:
            l = l0 * (1 + z)
            if lo < l < hi:
                n, d = np.interp(l, w, cn), np.interp(l, w, cd)
                if d > 0: out[l0] = (float(n / np.sqrt(d)), float(n / d), float(1 / np.sqrt(d)))
    return out


def solve(sp, zlo=None, zhi=None, flip=False):
    c = clean(sp)
    if c is None: return None
    w, r, W, cont, ok, fac = c
    if flip: r = -r
    tot, S, iw = score(w, r, W); res = {}
    for nm, q in (('all', np.ones(len(ZG), bool)), ('prior', (ZG >= (zlo if zlo is not None else 0)) & (ZG <= (zhi if zhi is not None else 9)))):
        if not q.any(): continue
        t = np.where(q, tot, -1); i = int(np.argmax(t)); far = np.abs(ZG - ZG[i]) > .006 * (1 + ZG[i]); t2 = np.where(far, t, -1); j = int(np.argmax(t2)); L = lines(w, r, W, ZG[i], int(iw[i]))
        res[nm] = dict(z=float(ZG[i]), chi=float(tot[i]), iw=int(iw[i]), groups={k: round(float(S[a, i]), 1) for a, k in enumerate(G) if S[a, i] != 0}, lines={k: tuple(round(x, 3) for x in v) for k, v in L.items()}, z2=float(ZG[j]), chi2=float(tot[j]))
    res['fac'] = float(fac); res['cont'] = float(np.nanmedian(cont[ok])); return res
