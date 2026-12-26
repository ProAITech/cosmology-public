"""Workbench Entry 247, post hoc (after the frozen result): f_h by stellar mass, measured (Euclid DR1, ref 770, Fig. 6)
against the QUMOND predictions of mond_halo_flattening.json, combining the three redshift bins at each mass with the
published inverse-variance weights. Run from code/.  -> mond_halo_flattening_posthoc.json"""
import json, sys
import numpy as np
sys.path.insert(0, '.')
from mond_halo_flattening import BINS
R = json.load(open('mond_halo_flattening.json'))
runs = {'A': R['baseline_A_round_gas'], 'B': R['baseline_B_flattened']}
runs.update(R['reported'])
groups = {'10.25': [1, 7, 13], '10.75': [2, 8, 14], '11.25': [3, 9, 15]}
out = {'measured': {}, 'predicted': {}}
for g, ks in groups.items():
    w = np.array([1 / BINS[k][3]**2 for k in ks]); f = np.array([BINS[k][2] for k in ks])
    out['measured'][g] = [round(float(np.sum(w * f) / w.sum()), 4), round(float(w.sum()**-0.5), 4)]
for name, run in runs.items():
    row = {}
    for g, ks in groups.items():
        w = np.array([1 / BINS[k][3]**2 for k in ks]); f = np.array([run['bins'][str(k)]['f_h'] for k in ks])
        row[g] = round(float(np.sum(w * f) / w.sum()), 4)
    row['ratio_high_low'] = round(row['11.25'] / row['10.25'], 2)
    out['predicted'][name] = row
m, s = out['measured']['10.25']
best = max(out['predicted'].items(), key=lambda kv: kv[1]['10.25'])
out['lowest_mass'] = dict(measured=[m, s], highest_mond=best[1]['10.25'], variant=best[0],
                          sigma_above_highest=round((m - best[1]['10.25']) / s, 2))
mm = out['measured']
out['measured_ratio_high_low'] = round(mm['11.25'][0] / mm['10.25'][0], 2)
json.dump(out, open('mond_halo_flattening_posthoc.json', 'w'), indent=1)
print(json.dumps(out['measured'])); print(json.dumps(out['lowest_mass'])); print('measured high/low', out['measured_ratio_high_low'])
for k, v in out['predicted'].items(): print(k, v)
