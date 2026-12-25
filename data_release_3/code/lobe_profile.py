"""Radio light along the two lobes of Peyton-R30, in LOFAR (144 MHz) and GLEAM (200 MHz), in millijanskys per arcminute of length.
Run it in the folder with the programs of Peyton Survey Data Release 3 (data_release_3/code in the repository). They fetch the maps.
Strips 4 arcminutes long and 22 wide lie across an axis through UGC 3911 at position angle 28 degrees (north through east).
Compact sources are masked in LOFAR and taken out by a fit in GLEAM, and the masked share of a strip is filled with the mean of the rest.
Errors: the scatter of strips of the same size at random places and angles in the empty parts of the same fields."""
import csv
import numpy as np
from scipy import ndimage as nd
import gridpic, widelist, widelobes, widetest

STEP, HALF, PA = 4., 11., np.radians(28.)
EDGES = np.arange(-26, 30, STEP)
rng = np.random.default_rng(3)
o = [x for x in widelist.WIDE if x['no'] == 30][0]
hx, hy = [float(np.ravel(v)[0]) * 60 for v in gridpic.xy(o['ra'], o['dec'], np.array([o['home'][1]]), np.array([o['home'][2]]))]

def turn(x, y, x0, y0, angle):
    a, b = x - x0, y - y0
    return a * np.sin(angle) + b * np.cos(angle), a * np.cos(angle) - b * np.sin(angle)

def strip(V, good, along, across, low, beam, px, need):
    """Light in one strip in mJy per arcminute; px in arcminutes, beam in pixels."""
    k = (along >= low) & (along < low + STEP) & (np.abs(across) <= HALF) & good
    n = STEP * 2 * HALF / px ** 2
    return float(V[k].mean()) / beam * n / STEP if k.sum() >= need * n else np.nan

def scatter(V, good, empty, x, y, lim, beam, px, tries=6000):
    q, n = [], STEP * 2 * HALF / px ** 2
    for _ in range(tries):
        x0, y0 = rng.uniform(-lim, lim, 2); s, t = turn(x, y, x0, y0, rng.uniform(0, np.pi))
        k = (np.abs(s) < STEP / 2) & (np.abs(t) <= HALF)
        if k.sum() < .9 * n or (k & ~empty).sum() > .02 * n: continue
        v = strip(V, good, s + STEP / 2, t, 0., beam, px, .4)
        if np.isfinite(v): q.append(v)
    return 1.48 * np.median(np.abs(q - np.median(q))), len(q)

# LOFAR: widelobes gives the 20 arcsecond map less the sky (millijanskys per beam), the mask of compact sources and the outline
m, d = widelobes.measure(o['ra'], o['dec'], o['size'], o['seeds'], z=o['home'][3], join=o['join'])
x, y = [v * 60 for v in gridpic.xy(o['ra'], o['dec'], d['A'], d['D'])]
px, beam, F, ok = d['px'] / 60, 1.1331 * (20 / d['px']) ** 2, d['F'], d['g'] & np.isfinite(d['F'])
s, t = turn(x, y, hx, hy, PA)
lofar = [strip(F, ok, s, t, e, beam, px, .4) for e in EDGES[:-1]]
e1, n1 = scatter(F, ok, ~nd.binary_dilation(d['R'], iterations=int(3 / px)), x, y, o['size'] / 2 - 3, beam, px)

# GLEAM: widetest fits LOFAR's picture and the compact sources to the GLEAM map; Gs is the map without the compact sources (Jy per beam)
z, g = widetest.run(o, 'GLEAM')
N, px = g['G'].shape[0], 45 / 60
fx, fy = map(float, z['beam'].split('x')); beam = 1.1331 * fx * fy / px ** 2
j, i = np.mgrid[0:N, 0:N]; h = N * px / 2; x, y = h - (i + .5) * px, (j + .5) * px - h
w = g['cols'][0]; far = g['ok'] & (w < .02 * w.max())
P = np.stack([np.ones(N * N), x.ravel() / h, y.ravel() / h], 1); c = np.linalg.lstsq(P[far.ravel()], g['Gs'][far], rcond=None)[0]
G = (g['Gs'] - (P @ c).reshape(N, N)) * 1e3
s, t = turn(x, y, hx, hy, PA)
gleam = [strip(G, g['ok'], s, t, e, beam, px, .3) for e in EDGES[:-1]]
e2, n2 = scatter(G, g['ok'], w <= .05 * w.max(), x, y, h - 22, beam, px)

with open('lobe_profile.csv', 'w', newline='') as f:
    q = csv.writer(f); q.writerow(['arcmin_from_UGC_3911_northeast_positive', 'lofar_144MHz_mJy_per_arcmin', 'lofar_error', 'gleam_200MHz_mJy_per_arcmin', 'gleam_error'])
    for e, a, b in zip(EDGES[:-1], lofar, gleam): q.writerow([e + STEP / 2, round(a, 1), round(e1, 1), round(b, 1), round(e2, 1)])
a, b = np.array(lofar), np.array(gleam); r = (a @ b) / (a @ a)
print('light [mJy]', round(a.sum() * STEP), round(b.sum() * STEP), '| empty strips', n1, n2, '| GLEAM/LOFAR', round(r, 2), '+-', round(e2 / np.sqrt(a @ a), 2), '| chi2', round(float(((b - r * a) ** 2).sum() / e2 ** 2), 1), 'for', len(a) - 1)
