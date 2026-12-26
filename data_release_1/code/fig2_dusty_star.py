"""Figure 2 of the first Peyton Survey paper (Peyton-2), from the tables in data/. Run it in a Claude Science cell: exec(open(...).read()).
Needs H = the folder of this file, and OUT = where the picture goes."""
import os, datetime as dt
import numpy as np, pandas as pd
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import matplotlib; import matplotlib.pyplot as plt
from scipy.optimize import least_squares
INK, GRY, RED, BLU = '#1b1a17', '#8b897f', '#b0381e', '#1f5c99'
D_ = H + '/data/'; rd = lambda f: pd.read_csv(D_ + f)
A3, A3n, SN, GA, NW, TE = [rd('peyton2_' + f + '.csv') for f in ('asas3', 'asas3_neighbors', 'asassn_visits', 'gaia', 'neowise_w2', 'tess_hourly')]
SN = SN[SN.use]; jd = lambda y, m, d: dt.date(y, m, d).toordinal() + 1721424.5; yr = lambda t: 2010 + (np.asarray(t) - 2455197.5) / 365.25
# light by wavelength: catalog magnitudes, a 7,700 K star and two layers of dust fitted to the four WISE bands
h_, c_l, kB = 6.626e-34, 2.998e8, 1.381e-23
def Bnu(l, T): nu = c_l / (l * 1e-6); return 2 * h_ * nu**3 / c_l**2 / (np.exp(np.minimum(h_ * nu / (kB * T), 600)) - 1)
Fz = {'J': (1.235, 1594), 'H': (1.662, 1024), 'K': (2.159, 666.7), 'W1': (3.353, 309.54), 'W2': (4.603, 171.79), 'W3': (11.561, 31.674), 'W4': (22.088, 8.363), 'V': (.5448, 3636.), 'B': (.4361, 4063.), 'G': (.622, 3228.75), 'BP': (.511, 3552.), 'RP': (.777, 2554.65)}
mg_ = {'B': 11.769, 'V': 11.468, 'BP': 11.576, 'G': 11.440, 'RP': 11.194, 'J': 10.905, 'H': 10.824, 'K': 10.678, 'W1': 10.309, 'W2': 9.809, 'W3': 6.591, 'W4': 3.856}
lam = {k: Fz[k][0] for k in mg_}; AV = .15; Al = {'B': 1.32, 'V': 1., 'BP': 1.06, 'G': .85, 'RP': .65, 'J': .28, 'H': .18, 'K': .12, 'W1': .06, 'W2': .05, 'W3': .05, 'W4': .03}
Fd = {k: Fz[k][1] * 10**(-.4 * mg_[k]) * 10**(.4 * AV * Al[k]) for k in mg_}
Ts_ = 7700.; As = np.exp(np.mean([np.log(Fd[k] / (Bnu(lam[k], Ts_) * 1e26)) for k in ('RP', 'J', 'H')])); phot = {k: As * Bnu(lam[k], Ts_) * 1e26 for k in lam}; ex = {k: Fd[k] - phot[k] for k in ('W1', 'W2', 'W3', 'W4')}
def fd(x):
    m = lambda l: np.exp(x[0]) * Bnu(l, np.exp(x[1])) * 1e26 + np.exp(x[2]) * Bnu(l, np.exp(x[3])) * 1e26
    return [(np.log(m(lam[k])) - np.log(ex[k])) / s for k, s in (('W1', .1), ('W2', .05), ('W3', .05), ('W4', .05))]
best = min((least_squares(fd, [np.log(As * a), np.log(t1), np.log(As * b_), np.log(t2_)]) for a in (10, 100) for t1 in (800, 1300) for b_ in (1e4, 1e5) for t2_ in (180, 280)), key=lambda z: z.cost)
Ah, Th, Ac, Tc = np.exp(best.x); Ls = As * Ts_**4
print('dust', round(Th), round(Tc), 'share of starlight', round(Ah * Th**4 / Ls, 4), round(Ac * Tc**4 / Ls, 4), 'times the star', {k: round(Fd[k] / phot[k], 1) for k in ('W3', 'W4')})
apply_figure_style(sizes=(9, 8, 7)); plt.rcParams['savefig.bbox'] = 'tight'
fig = plt.figure(figsize=(7.1, 8.6), layout='constrained'); gs = fig.add_gridspec(4, 2)
a1, a2, a3, a4, a5, a6 = [fig.add_subplot(x) for x in (gs[0, 0], gs[0, 1], gs[1, :], gs[2, :], gs[3, 0], gs[3, 1])]
MON = 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split()
def dates(a, L, lo, hi): a.set_xlim(lo, hi); a.set_xticks([jd(*q) for q in L]); a.set_xticklabels([f'{MON[m-1]} {d}' + (f', {y}' if i == 0 or L[i-1][0] != y else '') for i, (y, m, d) in enumerate(L)])
for a, (lo, hi, L) in zip((a1, a2), ((jd(2000, 11, 10), jd(2001, 3, 30), [(2000, 12, 1), (2001, 1, 1), (2001, 2, 1), (2001, 3, 1)]), (jd(2004, 12, 30), jd(2005, 5, 28), [(2005, 1, 1), (2005, 2, 1), (2005, 3, 1), (2005, 4, 1), (2005, 5, 1)]))):
    x = A3n[(A3n.julian_date > lo) & (A3n.julian_date < hi)]; a.plot(x.julian_date, x.median_of_25_neighbors, '-', color=GRY, lw=1, label='25 neighbor stars')
    x = A3[(A3.julian_date > lo) & (A3.julian_date < hi)]; one = (abs(x.year - 2000.905) < .0012) & (x.light < .7)
    a.errorbar(x.julian_date[~one], x.light[~one], x.error[~one], fmt='o', ms=3, lw=.6, color=INK, label='this star (ASAS-3)')
    if one.any(): a.errorbar(x.julian_date[one], x.light[one], x.error[one], fmt='o', ms=3.4, lw=.6, color=INK, mfc='white'); a.text(x.julian_date[one].iloc[0] + 2.5, x.light[one].iloc[0], 'one night only', fontsize=7, color='#6B6B6B', va='center')
    a.set_ylim(.45, 1.12); dates(a, L, lo, hi)
a2.legend(loc='lower left', fontsize=7)
lo, hi = jd(2018, 8, 15), jd(2020, 4, 20); x = SN[(SN.julian_date > lo) & (SN.julian_date < hi)]; one = x.light < .2
a3.plot(x.julian_date[~one], x.light[~one], 'o', ms=2.4, color=INK, label='ASAS-SN'); a3.plot(x.julian_date[one], x.light[one], 'o', ms=3.4, color=INK, mfc='white')
for t_, l_ in zip(x.julian_date[one], x.light[one]): a3.text(t_ + 8, l_, 'one visit only', fontsize=7, color='#6B6B6B', va='center')
for s in (6,): y = TE[TE.sector == s]; a3.plot(y.bjd, y.light, '.', ms=1.6, color=RED, label='TESS')
g_ = GA[(GA.julian_date > lo) & (GA.julian_date < hi)]; a3.plot(g_.julian_date, g_.light, 's', ms=4, mfc='white', mec=BLU, mew=1.1, label='Gaia')
for i in (9, 10): a3.annotate('', (NW.julian_date[i], 1.045), (NW.julian_date[i], 1.115), arrowprops=dict(arrowstyle='-|>', color=RED, lw=.9, mutation_scale=7))
a3.text(NW.julian_date[9] + 6, 1.082, 'WISE: normal', fontsize=7, color=RED, va='center'); a3.text(NW.julian_date[10] + 6, 1.082, 'WISE: 11% up', fontsize=7, color=RED, va='center')
a3.set_ylim(0, 1.14); dates(a3, [(2018, 9, 1), (2018, 12, 1), (2019, 3, 1), (2019, 6, 1), (2019, 9, 1), (2019, 12, 1), (2020, 3, 1)], lo, hi); a3.legend(loc='lower right', fontsize=7)
lo, hi = jd(2026, 8, 7), jd(2026, 12, 31); y = TE[TE.sector >= 107].sort_values('bjd'); cut = np.r_[True, np.diff(y.bjd) > .3].cumsum()
for i, (_, q_) in enumerate(y.groupby(cut)): a4.plot(q_.bjd, q_.light, '-', color=RED, lw=1, label='TESS' if i == 0 else None)
x = SN[(SN.julian_date > lo) & (SN.julian_date < hi)]; a4.plot(x.julian_date, x.light, 'o', ms=2.4, color=INK, label='ASAS-SN')
a4.set_ylim(.68, 1.06); dates(a4, [(2026, 9, 1), (2026, 10, 1), (2026, 11, 1), (2026, 12, 1)], lo, hi); a4.legend(loc='lower left', fontsize=7)
for a in (a1, a2, a3, a4): a.set_ylabel('visible light (normal = 1)')
a5.plot(yr(GA.julian_date), GA.light, 'o', ms=2.4, color=INK); a5.errorbar(yr(NW.julian_date), NW.light, NW.light_error, fmt='D', ms=3.6, lw=.7, color=RED); a5.axvspan(yr(jd(2018, 9, 2)), yr(jd(2020, 3, 20)), color=GRY, alpha=.18, lw=0)
a5.set_xlim(2014, 2024.5); a5.set_ylim(.78, 1.2); a5.set_ylabel('brightness (normal = 1)'); a5.set_xlabel('year'); a5.text(2014.2, 1.165, 'infrared, 4.6 µm\n(NEOWISE)', color=RED, fontsize=8, va='top'); a5.text(2014.2, .87, 'visible light (Gaia)', color=INK, fontsize=8)
l_ = np.geomspace(.35, 40, 300); a = a6; a.plot(l_, As * Bnu(l_, Ts_) * 1e26, '-', color=GRY, lw=1.2); a.plot(l_, As * Bnu(l_, Ts_) * 1e26 + Ah * Bnu(l_, Th) * 1e26 + Ac * Bnu(l_, Tc) * 1e26, '-', color=RED, lw=1.2); a.plot([lam[k] for k in lam], [Fd[k] for k in lam], 'o', ms=3.6, color=INK)
a.set_xscale('log'); a.set_yscale('log'); a.set_ylim(2e-4, .6); a.set_xlim(.35, 40); a.set_xticks([.5, 1, 2, 5, 10, 20]); a.set_xticklabels(['0.5', '1', '2', '5', '10', '20']); a.set_yticks([1e-3, 1e-2, 1e-1]); a.set_yticklabels(['1', '10', '100']); a.minorticks_off(); a.set_xlabel('wavelength (µm)'); a.set_ylabel('light received (mJy)')
a.text(5.2, .0011, 'star alone', color='#6b6963', fontsize=8, ha='right'); a.text(3.0, .14, 'star plus\nwarm dust', color=RED, fontsize=8)
for a, l in zip((a1, a2, a5, a6), 'abef'): panel_letter(a, l, dx=-.15)
for a, l in zip((a3, a4), 'cd'): panel_letter(a, l, dx=-.07)
