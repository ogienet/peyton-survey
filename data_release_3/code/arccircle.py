"""Peyton-R2: the circle that the arc follows, how far from its center each kind of light peaks, and the same offset between radio and visible light for other finds, as a control."""
import sys, os; sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd, measure, ridge, arcfig; from scipy.optimize import least_squares; from scipy import ndimage as nd
P = pd.read_csv('peyton3/tables/thread_paths.csv')
def path(n, p): g = P[(P.number == n) & (P.path == p)]; return g.ra_deg.values, g.dec_deg.values
def unit(ra, de): r, d = np.radians(ra), np.radians(de); return np.stack([np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)], -1)
def fit(ra, de):
    """circle on the sky through a path: center, radius and scatter of the path around it, in degrees"""
    U = unit(ra, de); f = lambda x: np.degrees(np.arccos(np.clip(U@unit(x[0], x[1]), -1, 1)))-x[2]
    q = min((least_squares(f, x0, bounds=([80, 10, .5], [125, 60, 25])) for x0 in ((99.5, 33.1, 5.), (100, 34, 4.), (98, 31, 7.), (103, 35, 3))), key=lambda r: r.cost); return q.x, f(q.x).std()
def top(x, y):
    """place of the highest value of a smoothed profile, read between the bins with a parabola"""
    i = int(np.argmax(y)); 
    if i in (0, len(y)-1) or not np.isfinite(y[i-1]+y[i+1]) or min(y[i-1], y[i+1]) < -1e8: return x[i]
    a, b, c = y[i-1], y[i], y[i+1]; return x[i]+(x[1]-x[0])*.5*(a-c)/(a-2*b+c)
def peak(V, W, ra, de, parts, step=.04, reach=.6, bounds=.24):
    """distance of the brightest strip from a path, east positive, for each of so many pieces of it"""
    p, off, i = ridge.profile(None, None, ra, de, reach); w = np.asarray(W[p], float); v = np.asarray(V[p], float); b = np.arange(-reach, reach+1e-9, step); mid = (b[1:]+b[:-1])/2; out = []
    for k in range(parts):
        m = (w > 0) & (i*parts//len(ra) == k); t = np.histogram(off[m], b, weights=w[m])[0]; y = nd.gaussian_filter(np.histogram(off[m], b, weights=v[m])[0]/np.maximum(t, 1), 1.); y[np.abs(mid) > bounds] = -9e9; out.append(top(mid, y))
    return np.array(out)
def light(k):
    m = np.asarray(measure.M[k], float); ok = np.isfinite(m); q = np.nanpercentile(m[ok][::997], [1, 99.7]); return np.where(ok, np.clip(m, *q), 0), ok.astype(float)
if __name__ == '__main__':
    for p in ('drawn on the LOFAR map', 'drawn on the sulfur light'): x, s = fit(*path('Peyton-R2', p)); print(f'circle through the path {p}: center {x[0]:.2f} {x[1]:+.2f}, radius {x[2]:.2f}, scatter {s:.3f} degrees')
    e = np.linspace(-18, 43, 9); R = []
    for a, b in zip(e[:-1], e[1:]):
        mid, o = arcfig.radial(pa=(a, b)); R.append([round(a), round(b)]+[round(float(top(mid, nd.gaussian_filter(y, 1.))), 3) for y in o.values()])
    d = pd.DataFrame(R, columns=['position_angle_from_deg', 'position_angle_to_deg', 'LOFAR_peak_deg', 'Westerbork_peak_deg', 'sulfur_peak_deg']); print(d.to_string()); d.to_csv('.cache/fix/arc_radius.csv', index=False)
    for c in ('LOFAR_peak_deg', 'Westerbork_peak_deg'): x = d.sulfur_peak_deg-d[c]; print(f'{c}: {x.mean():.3f} +/- {x.std()/len(x)**.5:.3f} degrees inside the sulfur light')
    out = []
    for n, p, k, parts in (('Peyton-R2', 'drawn on the sulfur light', 'sii', 8), ('Peyton-R1', 'drawn on the oxygen light', 'oiii', 8), ('Peyton-R4', 'drawn on the sulfur light', 'sii', 6), ('Peyton-R5', 'drawn on the oxygen light', 'oiii', 6), ('Peyton-R6', 'drawn on the oxygen light', 'oiii', 4)):
        ra, de = path(n, p); A, B = light(k); r, o = peak(measure.V, measure.W, ra, de, parts), peak(A, B, ra, de, parts); x = r-o; out.append(dict(number=n, light=k, pieces=parts, radio_minus_visible_deg=round(float(x.mean()), 3), error_deg=round(float(x.std(ddof=1)/parts**.5), 3), each=' '.join(f'{q:+.2f}' for q in x))); print(out[-1], flush=True); del A, B
    pd.DataFrame(out).to_csv('.cache/fix/offset_control.csv', index=False)
