# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""The nine overlapping cuts on Euclid's shape scores (raw values, about 0 to 101 for each answer, weights and not percentages), the half-light radius (0.1 arcsec pixels) and the asymmetry.
Reads the files that b_scores.py wrote (<PEYTON_WORK>/euclid/zoo) and writes chosen.parquet: 41,321 galaxies from the release of November 2026."""
import os, glob, pandas as pd
D = os.environ.get('PEYTON_WORK', 'working_data') + '/euclid'
d = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + '/zoo/*.parquet'))], ignore_index=True)
cuts = {
    'disturbed':                  (d.merging_major_disturbance > 70) & (d.flux_radius > 7),
    'disturbed_and_large':        (d.merging_major_disturbance > 58) & (d.flux_radius > 12),
    'one_arm':                    (d.spiral_arm_count_1 > 80) & (d.flux_radius > 8) & (d.smooth_or_featured_smooth < 60),
    'one_arm_strict':             (d.spiral_arm_count_1 > 85) & (d.flux_radius > 9),
    'one_arm_and_disturbed':      (d.merging_major_disturbance > 50) & (d.spiral_arm_count_1 > 62) & (d.flux_radius > 7),
    'lopsided':                   (d.asymmetry > 1.0) & (d.merging_major_disturbance > 40) & (d.flux_radius > 10),
    'merger':                     (d.merging_merger > 97.5) & (d.merging_major_disturbance > 25) & (d.flux_radius > 9),
    'calm_with_structure':        (d.smooth_or_featured_featured_or_disk > 70) & (d.has_spiral_arms_yes < 20) & (d.disk_edge_on_yes < 12) & (d.merging_none > 55) & (d.flux_radius > 6),
    'calm_with_structure_looser': (d.smooth_or_featured_featured_or_disk > 62) & (d.has_spiral_arms_yes < 14) & (d.disk_edge_on_yes < 10) & (d.merging_none > 55) & (d.flux_radius > 7),
}
why = pd.Series('', index=d.index)
for k, m in cuts.items():
    why[m] += k + ' '
c = d[why != ''].assign(why=why[why != ''].str.strip())
c.to_parquet(D + '/chosen.parquet'); print(len(c)); print({k: int(m.sum()) for k, m in cuts.items()})
