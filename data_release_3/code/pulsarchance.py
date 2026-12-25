"""How often does a pulsar as young as PSR J0622+3749 lie as close to a random place as it does to the center of Peyton-R2's circle? Pulsars from the ATNF catalog as VizieR keeps it (B/psr)."""
import numpy as np, pandas as pd, urllib.request, urllib.parse, os
K = '.cache/known/psr.parquet'
def catalog():
    if os.path.exists(K): return pd.read_parquet(K)
    u = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source': 'B/psr/psr', '-out.max': 'unlimited', '-out': 'PSRJ,P0,P1,DM,Dist,Age,Edot,S400,S1400,Type', '-out.add': '_RAJ2000,_DEJ2000,_Glon,_Glat'})
    L = [l for l in urllib.request.urlopen(u, timeout=90).read().decode(errors='replace').splitlines() if l and not l.startswith('#')]; h = L[0].split('\t'); d = pd.DataFrame([l.split('\t') for l in L[3:]], columns=h)
    for c in d.columns:
        if c not in ('PSRJ', 'Type'): d[c] = pd.to_numeric(d[c].str.strip(), errors='coerce')
    d.to_parquet(K); return d
def unit(l, b): l, b = np.radians(l), np.radians(b); return np.stack([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)*np.ones_like(l)], -1)
if __name__ == '__main__':
    d = catalog(); y = d[d.Age < 3e5]; U = unit(y['_Glon'].values, y['_Glat'].values); L0, B0 = 181.717, 11.847; c0 = unit(np.array([L0]), B0); q = d[d.PSRJ.str.strip() == 'J0622+3749'].iloc[0]; s = float(np.degrees(np.arccos((c0@unit(np.array([q['_Glon']]), q['_Glat']).T)[0, 0]))); print(len(d), 'pulsars,', len(y), f'of them younger than 300,000 years; J0622+3749 lies {s:.2f} degrees from the center')
    l = np.arange(0, 360, .1); near = {b: (unit(l, b)@U.T).max(1) >= np.cos(np.radians(s)) for b in (B0, -B0)}; far = (l > 90) & (l < 270)
    print('share of places at galactic latitude +11.85 and -11.85 with such a pulsar as close: all longitudes %.3f, the half that faces away from the center %.3f (north %.3f, south %.3f)' % (np.mean([near[b].mean() for b in near]), np.mean([near[b][far].mean() for b in near]), near[B0][far].mean(), near[-B0][far].mean()))
