"""Draws the map of radio threads over the northern sky (figure 1). Reads the filtered fields that run_fil.py and run_sr.py write."""
import sys, os; sys.path.insert(0, os.getcwd())
import numpy as np, matplotlib, matplotlib.pyplot as plt, filfind as ff; from scipy.spatial import cKDTree; from astropy.coordinates import SkyCoord; import astropy.units as u
FM = [('R1', 'Silk Nebula', 115.7, 24.4), ('R2', 'Auriga arc', 101.5, 37.0), ('R3', 'G129.9+4.3', 30.4, 66.8), ('R4', 'G159.6+7.3', 81.6, 50.9), ('R5', 'G70.0\u221221.5', 318.6, 19.5), ('R6', 'Gemini filament', 108.9, 27.4), ('R7', 'G102.6+3.3', 330.14, 59.28)]
LB = {'R1': (133, 14), 'R2': (83, 16), 'R3': (38, 36), 'R4': (66, 27), 'R5': (297, 2), 'R6': (117, 9), 'R7': (344, 34)}
LIM = 2*np.sin(np.radians(95)/2)
def vec(a, d): a, d = np.radians(a), np.radians(d); return np.stack([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)], -1)
def allsky(layer, FC, n=2000, rmax=95.):
    """equal-area picture of the sky with the celestial north pole in the middle, right ascension running counterclockwise"""
    FT = cKDTree(vec(FC[:, 1], FC[:, 2])); g = (np.arange(n)-(n-1)/2)/(n/2)*np.sin(np.radians(rmax/2))*2; X, Y = np.meshgrid(g, g); r = np.hypot(X, Y); ok = r < 2*np.sin(np.radians(rmax/2)); th = 2*np.arcsin(np.clip(r/2, 0, 1)); dec = 90-np.degrees(th); ra = np.degrees(np.arctan2(-X, -Y)) % 360
    out = np.zeros((n, n), np.float32); d, i = FT.query(vec(ra[ok], dec[ok]), k=1); f = FC[i]
    r0, d0 = np.radians(f[:, 1]), np.radians(f[:, 2]); r1, d1 = np.radians(ra[ok]), np.radians(dec[ok]); c = np.sin(d0)*np.sin(d1)+np.cos(d0)*np.cos(d1)*np.cos(r1-r0); x = np.degrees(np.cos(d1)*np.sin(r1-r0)/c); y = np.degrees((np.cos(d0)*np.sin(d1)-np.sin(d0)*np.cos(d1)*np.cos(r1-r0))/c)
    N = ff.N; col = np.round((N-1)/2-x*3600/ff.PX).astype(int); row = np.round((N-1)/2+y*3600/ff.PX).astype(int); k = (col >= 0) & (col < N) & (row >= 0) & (row < N) & (c > .5); v = np.zeros(len(i), np.float32); v[k] = np.asarray(layer)[i[k], row[k], col[k]]; out[ok] = v; return out, ok
def pol(ra, dec): r = 2*np.sin(np.radians(90-np.asarray(dec, float))/2); a = np.radians(np.asarray(ra, float)); return -r*np.sin(a), -r*np.cos(a)
def picture():
    FC = np.load('.cache/sr_fields.npy'); s, ok = allsky(np.load('.cache/sr_s.npy', mmap_mode='r'), FC); cov, _ = allsky(np.load('.cache/sr_d.npy', mmap_mode='r'), FC)
    g8 = np.clip((s.astype(float)-16)/(88-16), 0, 1); rgb = (matplotlib.colormaps['magma'](g8)[..., :3]*255).astype(np.uint8); rgb[ok & (cov == 0)] = (226, 226, 230); rgb[~ok] = 255; return rgb
def fig1(rgb):
    t = np.linspace(0, 360, 721); gp = SkyCoord(t*u.deg, np.zeros(721)*u.deg, frame='galactic').icrs; k = gp.dec.deg > -4
    fig, a = plt.subplots(figsize=(6.4, 6.4)); a.imshow(rgb, origin='lower', extent=(-LIM, LIM, -LIM, LIM), interpolation='antialiased')
    for d in (0, 30, 60): x, y = pol(t, np.full(t.shape, d)); a.plot(x, y, color='white', lw=.4, alpha=.55); xx, yy = pol(166, d-3 if d else 4); a.text(xx, yy, f'{d:+d}\u00b0' if d else '0\u00b0', color='white', fontsize=7.6, ha='center', va='center')
    for h in range(0, 24, 3): x, y = pol(np.full(60, h*15), np.linspace(-4, 88, 60)); a.plot(x, y, color='white', lw=.3, alpha=.35); xx, yy = pol(h*15, -9.5); a.text(xx, yy, f'{h} h', fontsize=7.6, ha='center', va='center', color='#444444')
    x, y = pol(gp.ra.deg, gp.dec.deg); x[~k] = np.nan; a.plot(x, y, color='#3a86c8', lw=1)
    for n_, nm, r_, d_ in FM: x, y = pol(r_, d_); X, Y = pol(*LB[n_]); a.plot([x, X], [y, Y], color='#7CFC9A', lw=.8); a.plot(x, y, 'o', mfc='none', mec='#7CFC9A', ms=7, mew=1.1); a.text(X, Y, f'{n_}  {nm}', color='black', fontsize=7.8, ha='center', va='center', bbox=dict(fc='#7CFC9A', ec='none', pad=1.4))
    for nm, r_, d_ in [('Loop I', 208, 22), ('Loop III', 222, 62), ('Milky Way', 293.5, 38.6), ('Cygnus Loop', 311, 20)]: x, y = pol(r_, d_); a.text(x, y, nm, color='white' if nm != 'Milky Way' else '#1f5c95', fontsize=7.8, ha='center', va='center', bbox=dict(fc='black', ec='none', alpha=.5, pad=1) if nm != 'Milky Way' else None)
    a.set_xlim(-LIM*1.09, LIM*1.09); a.set_ylim(-LIM*1.09, LIM*1.09); a.axis('off'); plt.subplots_adjust(0, 0, 1, 1); return fig
