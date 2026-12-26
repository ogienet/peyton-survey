"""How much light did the lensing candidates gain in ASAS-SN, compared with what the lens model gives for the star's own light?

ASAS-SN's pixels are large, so neighbors shine into them. Their light stays the same while the star brightens. So this program
takes the light gained, in millijanskys, and divides it by the gain of the lens model for the star alone. The star's own light
comes from Gaia's brightness and color (Gaia DR3 documentation, tables 5.8 and 5.9). For the three stars without neighbors these
formulas miss the light of the quiet star by 1% to 16%, which the errors leave out. The error is the larger one of two: that of the
fit, and the scatter of the gain when the lens curve is moved to other dates, where the star is quiet.

Run it from the folder data_release_1:  python code/asassn_gain.py
It prints the columns gain_over_model and gain_error of tables/telescope_ratios.csv."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
R = sys.argv[1].rstrip('/') + '/' if len(sys.argv) > 1 else './'
fits = pd.read_csv(R + 'tables/lens_fits.csv').set_index('number')
cat = pd.read_csv(R + 'tables/peyton_catalog.csv').set_index('number')
rises = pd.concat([pd.read_csv(R + 'tables/' + n) for n in ('lens_like_rises_394.csv', 'gaia_brightenings.csv')]).dropna(subset=['peyton']).drop_duplicates('peyton').set_index('peyton')

def magnification(u):
    u = np.clip(u, 1e-4, 1e3)
    return (u*u + 2) / (u*np.sqrt(u*u + 4))

def sun(t, ra, dec):
    """The Sun's place as seen from Earth, along north and east at the star, in astronomical units."""
    n = t - 2451545.0
    L = np.radians((280.46 + .9856474*n) % 360); g = np.radians((357.528 + .9856003*n) % 360)
    lam = L + np.radians(1.915*np.sin(g) + .02*np.sin(2*g)); r = 1.00014 - .01671*np.cos(g) - .00014*np.cos(2*g); ep = np.radians(23.439)
    X = np.array([r*np.cos(lam), r*np.sin(lam)*np.cos(ep), r*np.sin(lam)*np.sin(ep)]); a, d = np.radians(ra), np.radians(dec)
    return np.array([-np.sin(d)*np.cos(a), -np.sin(d)*np.sin(a), np.cos(d)]) @ X, np.array([-np.sin(a), np.cos(a), 0]) @ X

def models(f, t, ra, dec):
    """The lens model of lens_fits.csv at the times t. With Earth's motion the table does not say on which side the lens passed, so both are given."""
    tau = (t - f.closest_approach_jd) / f.tE_days
    if f.with_earth_motion != 'yes':
        return [magnification(np.sqrt(tau**2 + f.u0**2))]
    t0 = f.closest_approach_jd; at = lambda x: np.array(sun(x, ra, dec)); h = .5
    v = (at(np.array([t0 + h])) - at(np.array([t0 - h]))) / (2*h); dn, de = at(t) - at(np.array([t0])) - v*(t - t0)
    return [magnification(np.sqrt((tau + f.piE_north*dn + f.piE_east*de)**2 + (s*f.u0 - f.piE_north*de + f.piE_east*dn)**2)) for s in (1, -1)]

def own_light(g, x, band):
    """Light of the star alone in millijanskys, from Gaia's G and BP-RP."""
    m = g + .02704 - .01424*x + .2156*x**2 - .01426*x**3 if band == 'V' else g - .2199 + .6365*x + .1548*x**2 - .0064*x**3
    return 3631e3 * 10**(-.4*m)

def nights(d, band):
    x = d[d.survey.str.startswith('ASAS-SN') & (d.band == band)]; x = x[np.isfinite(x.value) & (x.error > 0)]; out = []
    for (cam, n), y in x.groupby(['camera', np.floor(x.julian_date - .5)]):
        if len(y) > 1:
            md = np.median(y.value); s = max(1.4826*np.median(abs(y.value - md)), np.median(y.error))
            out.append((cam, y.julian_date.mean(), md, 1.253*s/np.sqrt(len(y))))
    return pd.DataFrame(out, columns=['cam', 't', 'f', 'e'])

def moved(star, band, own):
    """Scatter of the gain when the lens curve is laid over other dates, every 7 days, without the nights of the event itself."""
    N = nights(pd.read_csv(R + f'lightcurves/{star}.csv'), band); f, c = fits.loc[star], cat.loc[star]
    g = np.linspace(-2000, 2000, 8001); curve = models(f, f.closest_approach_jd + g, c.ra_deg, c.dec_deg)[0]; A = lambda t: np.interp(t - f.closest_approach_jd, g, curve)
    A0 = A(N.t.values); top = A0.max() - 1; need = max(3, .6*(A0 - 1 > .25*top).sum()); N = N[np.abs(A0 - 1) < .02]; out = []
    cams = [x for x in N.cam.unique() if (N.cam == x).sum() > 8]; N = N[N.cam.isin(cams)]; t, y, cam = N.t.values, N.f.values, N.cam.values
    s = {x: 1.4826*np.median(np.abs(y[cam == x] - np.median(y[cam == x]))) for x in cams}; w = 1/np.array([s[x] for x in cam])
    D = np.column_stack([(cam == x).astype(float) for x in cams])
    for d in np.arange(t.min() - f.closest_approach_jd, t.max() - f.closest_approach_jd, 7.):
        a = A(t - d) - 1
        if (a > .25*top).sum() >= need: out.append(np.linalg.lstsq(np.column_stack([D, a])*w[:, None], y*w, rcond=None)[0][-1]/own)
    return np.std(out) if len(out) > 20 else 0.

def gain(star, band):
    """Fit: light = a level for each camera + S * (magnification - 1). S is the light that was magnified, in millijanskys."""
    N = nights(pd.read_csv(R + f'lightcurves/{star}.csv'), band); best = None
    for A in models(fits.loc[star], N.t.values, cat.loc[star].ra_deg, cat.loc[star].dec_deg):
        rise = np.abs(A - 1) > .02; e = N.e.values.copy(); cams = []
        for c in N.cam.unique():
            m = (N.cam == c).values; q = m & ~rise
            if q.sum() > 8:
                cams.append(c); e[m] *= max(1, 1.4826*np.median(np.abs(N.f.values[q] - np.median(N.f.values[q]))/e[q]))
        k = N.cam.isin(cams).values; w = 1/e[k]
        X = np.column_stack([(N.cam == c).values[k].astype(float) for c in cams] + [(A - 1)[k]]) * w[:, None]; y = N.f.values[k]*w
        C = np.linalg.inv(X.T @ X); p = C @ (X.T @ y); chi = np.minimum((y - X @ p)**2, 25).sum()
        if best is None or chi < best[0]:
            best = chi, p[-1], np.sqrt(C[-1, -1]), np.average(p[:-1], weights=[1/C[j, j] for j in range(len(cams))])
    g, x = rises.loc[star, 'g_magnitude'], rises.loc[star, 'color_bp_rp']; own = own_light(g, x, band)
    return best[1]/own, max(best[2]/own, moved(star, band, own)), best[3]/own

if __name__ == '__main__':
    t = pd.read_csv(R + 'tables/telescope_ratios.csv', dtype=str, keep_default_na=False)
    print('number      band  gain_over_model  gain_error  quiet_light_over_own')
    for i, r in t.iterrows():
        if r.survey == 'ASAS-SN' and r.number != 'Peyton-19':   # the light of Peyton-19 is listed under another star
            a, b, c = gain(r.number, r.band); print(f'{r.number:11s} {r.band:4s} {a:14.3f} {b:12.3f} {c:12.2f}')
