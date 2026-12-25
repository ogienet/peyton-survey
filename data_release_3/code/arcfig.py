"""Draws figure 3: the radio arc in Auriga in LOFAR, Westerbork and sulfur light, with the circle that it follows."""
import sys, os; sys.path.insert(0, os.getcwd())
import numpy as np, json, gridpic, othersky, measure, othertest as ot, matplotlib.pyplot as plt
T = json.load(open('.cache/threads.json')); CP = json.load(open('.cache/copies.json')); A_ = 'Auriga-Lynx arc (LOFAR ridge)'
RA1, DE1, Z1 = 101.4, 36.1, 9.6; PT = {'LOFAR': [6.8, 4.6, 5.5, 3.1, 5.0], 'Westerbork': [1.8, 2.7, 5.7, 4.1, 4.3]}
def circle(ra0, de0, r, a, b, n=80):
    """points on a circle around ra0, de0 with radius r, from position angle a to b, all in degrees"""
    t = np.radians(np.linspace(a, b, n)); r = np.radians(r); d0 = np.radians(de0); d = np.arcsin(np.sin(d0)*np.cos(r)+np.cos(d0)*np.sin(r)*np.cos(t)); l = np.radians(ra0)+np.arctan2(np.sin(t)*np.sin(r)*np.cos(d0), np.cos(r)-np.sin(d0)*np.sin(d)); return np.degrees(l) % 360, np.degrees(d)
def nice(a, f, ra, de, z, title, cmap='inferno', q=(4, 99.5), rs=None, ds=None, col='white'):
    n = f.shape[0]; px = z*3600/n; v = np.nanpercentile(f, q); h = z/2; X, Y, A, D = gridpic.radec(ra, de, n, px); a.imshow(f, origin='lower', cmap=cmap, vmin=v[0], vmax=v[1], extent=(h, -h, -h, h), interpolation='bilinear', rasterized=True); A2 = (A-ra+180) % 360-180+ra
    ds = ds or (1 if z < 5 else 2 if z < 9 else 4); rs = rs or min([.5, 1, 2, 4, 5, 10], key=lambda w: abs(np.log(w*np.cos(np.radians(de))/ds)))
    lv = np.arange(np.floor((ra-60)/rs)*rs, ra+60, rs); a.contour(X, Y, A2, levels=lv, colors=col, linewidths=.35, alpha=.4); ld = np.arange(-90, 90.1, ds); a.contour(X, Y, D, levels=ld, colors=col, linewidths=.35, alpha=.4); xb = X[0]
    tx = [(np.interp(l_, A2[0][::-1], xb[::-1]) if A2[0][0] > A2[0][-1] else np.interp(l_, A2[0], xb), l_) for l_ in lv if min(A2[0]) < l_ < max(A2[0])]; ty = [(np.interp(l_, D[:, 0], Y[:, 0]), l_) for l_ in ld if D[:, 0].min() < l_ < D[:, 0].max()]
    a.set_xticks([p_ for p_, _ in tx]); a.set_xticklabels([f'{l_ % 360:g}\u00b0' for _, l_ in tx]); a.set_yticks([p_ for p_, _ in ty]); a.set_yticklabels([f'{l_:+g}\u00b0' for _, l_ in ty]); a.set_xlim(h, -h); a.set_ylim(-h, h); a.set_title(title, loc='left')
def rails(a, nm, ra, de, g=.35, col='#7CFC9A'):
    x, y = map(np.asarray, gridpic.xy(ra, de, np.array(T[nm]['ra']), np.array(T[nm]['dec'])))
    for i in (0, -1): j = 4 if i == 0 else -5; dx, dy = x[j]-x[i], y[j]-y[i]; L_ = np.hypot(dx, dy); ux, uy = dx/L_, dy/L_; a.plot([x[i]-ux*.1, x[i]-ux*(g+.45)], [y[i]-uy*.1, y[i]-uy*(g+.45)], color=col, lw=1.4)
def histax(a, nm, lab):
    c_ = np.array(CP[nm]['copies']); v = CP[nm]['value']; a.hist(c_, bins=np.arange(np.floor(min(c_.min(), -30)/4)*4, max(v, c_.max())+8, 4), color='#8d99ae', lw=0); a.axvline(v, color='#b5179e', lw=1.6); a.set_xlabel('Excess on the path (\u00b5Jy per 20\u2033 beam)'); a.set_ylabel('Number of copies'); a.set_ylim(0, a.get_ylim()[1]*1.16); m, s = ot.rob(c_); a.text(v, a.get_ylim()[1]*.97, f'{lab}  \n{(v-m)/s:.1f} sigma  ', ha='right', va='top', color='#b5179e'); a.text(.03, .97, f'{len(c_)} copies', transform=a.transAxes, ha='left', va='top', color='#5c677d')
def radial(ca=99.5, cd=33.1, pa=(-18, 43), lo=4.2, hi=5.8, step=.04):
    """brightness by distance from the center of the circle, over the position angles that the arc covers, each scaled to its peak"""
    import healpy as hp; from scipy import ndimage as nd
    p = hp.query_disc(4096, hp.ang2vec(101.5, 36.8, lonlat=True), np.radians(5.2), nest=True); ra, de = hp.pix2ang(4096, p, nest=True, lonlat=True); a0, d0, a1, d1 = np.radians(ca), np.radians(cd), np.radians(ra), np.radians(de)
    r = np.degrees(np.arccos(np.clip(np.sin(d0)*np.sin(d1)+np.cos(d0)*np.cos(d1)*np.cos(a1-a0), -1, 1))); t = np.degrees(np.arctan2(np.sin(a1-a0)*np.cos(d1), np.cos(d0)*np.sin(d1)-np.sin(d0)*np.cos(d1)*np.cos(a1-a0)))
    wa, wb, *_ = othersky.grab('WENSS', 5, (102., 36.5), 7.); s = np.asarray(measure.M['sii'][p], float); ok = np.isfinite(s); s = np.where(ok, np.clip(s, *np.nanpercentile(s, [1, 97])), 0)
    D = {'LOFAR, 144 MHz': (np.asarray(measure.V[p], float), np.asarray(measure.W[p], float)), 'Westerbork, 325 MHz': (wa[p], wb[p]), 'Sulfur light': (s, ok.astype(float))}; b = np.arange(lo, hi+1e-9, step); mid = (b[1:]+b[:-1])/2; out = {}
    for k, (v, w) in D.items():
        q = (t > pa[0]) & (t < pa[1]) & (r > b[0]) & (r < b[-1]) & (w > 0); i = np.digitize(r[q], b)-1; y = np.bincount(i, v[q], len(mid))/np.maximum(np.bincount(i, w[q], len(mid)), 1e-9); y = y-np.median(y[np.abs(mid-5) > .35]); out[k] = y/nd.gaussian_filter(y, 1.).max()
    return mid, out
def arcfig(panel_letter):
    z = np.load('.cache/fig3_maps.npz'); wa, wb, *_ = othersky.grab('WENSS', 5, (RA1, DE1), 7.2); ra, dec = np.array(T[A_]['ra']), np.array(T[A_]['dec'])
    fig, ax = plt.subplots(3, 2, figsize=(6.6, 9.1), gridspec_kw=dict(height_ratios=[2.35, 2.35, 1.1]))
    for a, f, t, cm, q in [(ax[0, 0], z['L'], 'LOFAR, 144 MHz', 'inferno', (4, 98.6)), (ax[0, 1], z['W'], 'Westerbork (WENSS), 325 MHz', 'inferno', (4, 99.3)), (ax[1, 0], z['S'], 'Sulfur light, [S II]', 'viridis', (3, 99.4))]:
        a.set_facecolor('#e2e2e6'); nice(a, f, RA1, DE1, Z1, t, cmap=cm, q=q); rails(a, A_, RA1, DE1, g=.5); a.set_xlabel('Right ascension')
        for p0, p1_ in ((-18, -62), (82, 150)): cx, cy = map(np.asarray, gridpic.xy(RA1, DE1, *circle(99.5, 33.1, 4.95, p0, p1_))); a.plot(cx, cy, ls=(0, (1, 2.2)), color='white', lw=1.3)
    for a in ax[:2, 0]: a.set_ylabel('Declination')
    a = ax[1, 1]; x5 = np.arange(1, 6); a.plot(x5-.06, PT['LOFAR'], 'o', color='#b5179e', ms=7, label='LOFAR, 144 MHz'); a.plot(x5+.06, PT['Westerbork'], 's', color='#1d6fa5', ms=6.5, label='Westerbork, 325 MHz'); a.axhline(0, color='#999999', lw=.6); a.set_ylim(-.4, 8.8); a.set_xlim(.5, 5.5); a.set_xticks(x5); a.set_xticklabels(['1\neast', '2', '3', '4', '5\nwest']); a.set_xlabel('Fifth of the arc'); a.set_ylabel('Excess in units of the copies\u2019 scatter (sigma)'); a.legend(loc='upper right'); a.set_title('Each part on its own', loc='left')
    m_, R_ = radial(); a = ax[2, 0]; a.axhline(0, color='#999999', lw=.6)
    for n_, c_, l_, w_ in (('LOFAR, 144 MHz', '#b5179e', '-', 1.6), ('Westerbork, 325 MHz', '#1d6fa5', (0, (4, 1.6)), 1.2), ('Sulfur light', '#2d6a4f', (0, (1, 1)), 1.7)): a.step(m_, R_[n_], where='mid', color=c_, ls=l_, lw=w_, label=n_)
    a.set_xlim(4.3, 5.7); a.set_ylim(-.62, 1.95); a.set_yticks([-.5, 0, .5, 1]); a.set_xlabel('Distance from the center of the circle (degrees)'); a.set_ylabel('Brightness\n(share of the peak)'); a.legend(loc='upper left', handlelength=2.2, labelspacing=.25, borderaxespad=.1)
    histax(ax[2, 1], A_, 'Arc')
    for q__, l_ in zip(ax.ravel(), 'abcdef'): panel_letter(q__, l_, dx=-.13 if l_ in 'abc' else -.17, dy=1.03)
    plt.tight_layout(pad=.5, w_pad=1.2, h_pad=.9); return fig
