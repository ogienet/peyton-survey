"""Figure 4 of the first Peyton Survey paper (Peyton-30 to 37), from the light curve files of Data Release 1. Run it in a Claude Science cell: exec(open(...).read()).
Needs LCF = the folder with Peyton-30.csv to Peyton-37.csv."""
import os
import numpy as np, pandas as pd
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import matplotlib; import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
INK, TEAL, LIGHT, BLU = '#1b1a17', '#1f7a75', '#A9A69E', '#1f5c99'
yr = lambda t: 2010 + (np.asarray(t, float) - 2455197.5) / 365.25
EVENT = {30: ((2018.4, 2019.1), (2023.2, 2023.7)), 31: ((2018.4, 2018.95),), 32: ((2016.0, 2016.7),), 33: ((2017.8, 2019.2),), 34: ((2018.3, 2020.2),), 35: ((2017.2, 2017.6),), 36: ((2019.0, 2019.9),), 37: ((2018.9, 2027.2),)}
def quiet(n, t): y = yr(t); return ~np.any([(y > a) & (y < b) for a, b in EVENT[n]], axis=0)
def bins(t, f, e, w):
    j = np.floor(np.asarray(t) / w); out = []
    for u in np.unique(j):
        k = j == u; m = k.sum(); s = np.nanmedian(e[k]) / np.sqrt(m)
        out.append((np.mean(t[k]), np.median(f[k]), max(s, 1.253 * np.std(f[k]) / np.sqrt(m) if m > 2 else 0)))
    return np.array(out).T
def ground(d, n):
    """ASAS-SN: every camera and band divided by its own quiet median, then nightly medians of at least two exposures"""
    d = d[d.survey.str.startswith('ASAS-SN') & np.isfinite(d.value) & (d.error > 0)].copy(); d['c'] = d.camera.astype(str) + d.band
    q = quiet(n, d.julian_date.values); g = d[q].groupby('c').value; med, cnt = g.median(), g.size(); d = d[d.c.map(cnt).fillna(0) >= 25]
    d['f'] = d.value / d.c.map(med); d['e'] = d.error / d.c.map(med); d = d[d.e < .4]; g = d.groupby(np.floor(d.julian_date))
    o = pd.DataFrame(dict(t=g.julian_date.mean(), f=g.f.median(), n=g.f.size(), e=g.e.median() / np.sqrt(g.f.size()))); return o[o.n >= 2]
apply_figure_style(sizes=(8.5, 7.5, 7)); fig, axs = plt.subplots(4, 2, figsize=(7.1, 6.8), layout='constrained'); LOW = {}
for ax, n in zip(axs.flat, range(30, 38)):
    d = pd.read_csv(f'{LCF}/Peyton-{n}.csv'); lo, hi = [], []
    for sv, bd, kind, w in (('ZTF', 'r', 'o', 12), ('ASAS-SN', '', 'o', {35: 4, 33: 6}.get(n, 12)), ('OGLE', 'I', 'v', 0), ('NEOWISE', 'W2' if n == 37 else 'W1', 'w', 20), ('Gaia', 'G', 'g', 0)):
        x = d[d.survey.str.startswith(sv) & ((d.band == bd) | (bd == ''))]
        if len(x) < 8: continue
        if sv == 'ASAS-SN':
            o = ground(d, n); t, f, e = bins(o.t.values, o.f.values, o.e.values, w); k = e < .06
        else:
            x = x.dropna(subset=['value', 'error']); t, v, e = x.julian_date.values.astype(float), x.value.values.astype(float), x.error.values.astype(float); m = np.median(v[quiet(n, t)])
            if 'mag' in x.unit.iloc[0]: f = 10**(-.4 * (v - m)); e = f * e / 1.0857
            else: f = v / m; e = e / m
            if w: t, f, e = bins(t, f, e, w)
            k = e < (.08 if sv == 'ZTF' else 9)
        t, f, e = t[k], f[k], e[k]; LOW[(n, sv)] = round(float(f.min()), 3)
        ax.errorbar(yr(t), f, e, fmt={'g': 'o', 'w': 'D', 'o': 's', 'v': 'v'}[kind], ms={'g': 2.6, 'w': 3.4, 'o': 2., 'v': 2.6}[kind], color={'g': INK, 'w': TEAL, 'o': LIGHT, 'v': BLU}[kind], lw=.5, zorder={'g': 5, 'w': 4, 'o': 2, 'v': 3}[kind]); lo.append(f.min()); hi.append(f.max())
    a, c = min(lo), max(max(hi), 1.04); ax.set_ylim(a - (c - a) * .08, c + (c - a) * .08); ax.set_xlim(2013.9 if n != 32 else 2012.9, 2027.1); ax.set_xticks([2014, 2016, 2018, 2020, 2022, 2024, 2026]); ax.locator_params(axis='y', nbins=5)
    ax.set_title(f'Peyton-{n}', loc='left', fontsize=7.5, color=INK, pad=3)
h = [Line2D([], [], marker='o', ls='', color=INK, ms=3.2, label='Gaia'), Line2D([], [], marker='D', ls='', color=TEAL, ms=3.8, label='NEOWISE infrared (3.4 µm, for Peyton-37 4.6 µm)'), Line2D([], [], marker='s', ls='', color=LIGHT, ms=3, label='ZTF or ASAS-SN'), Line2D([], [], marker='v', ls='', color=BLU, ms=3.2, label='OGLE')]
fig.legend(handles=h, loc='outside upper center', ncols=4, fontsize=7.5); fig.supxlabel('year', fontsize=8.5); fig.supylabel('brightness (normal = 1)', fontsize=8.5)
print(LOW)
