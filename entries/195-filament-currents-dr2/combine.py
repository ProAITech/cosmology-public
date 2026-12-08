"""Entry 195, after the decision: the three grids combined, and Entry 68/69 corrected for the response truncation measured
here.  Reads results.json and code/filament_spice.json.  Run: python3 entries/195-filament-currents-dr2/combine.py"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
R = json.load(open(os.path.join(HERE, 'results.json'))); E = json.load(open(os.path.join(ROOT, 'code', 'filament_spice.json')))
AMP17, ROT = 0.1652, 0.71
corr = R['result']['inj10']['dB_fixed_mask'] / R['result']['inj10']['dB']
dr2 = (R['readings']['I17'], R['readings']['I17_sd'])
d1 = E['rows']['SPICE-RACS DR1, single sources']; dr1 = (d1['est'] * corr, d1['sd'] * corr)
lh = E['rows']['LoTSS, half the signal lost']; lf = E['rows']['LoTSS, Entry 13 (no signal lost)']
def comb(*xs):
    w = [1 / s ** 2 for _, s in xs]; m = sum(a * x for a, (x, _) in zip(w, xs)) / sum(w); return m, 1 / math.sqrt(sum(w))
def row(m, s):
    lim = max(m, 0) + 2 * s
    return dict(I17=round(m, 3), sd=round(s, 3), lim17=round(lim, 3), step_rf=round(lim * AMP17, 4), share=round(lim * AMP17 / ROT, 4),
                lim17_ne4e6=round(lim / 0.4, 2))
out = dict(response_correction_entry68=round(corr, 4),
           dr1_corrected=row(*dr1), dr1_as_published=row(d1['est'], d1['sd']),
           dr2=row(*dr2), all_lotss_half_lost=row(*comb(dr2, dr1, (lh['est'], lh['sd']))), all_lotss_none_lost=row(*comb(dr2, dr1, (lf['est'], lf['sd']))),
           entry69_both_grids_corrected=dict(lotss_half=row(*comb(dr1, (lh['est'], lh['sd']))), lotss_none=row(*comb(dr1, (lf['est'], lf['sd'])))))
json.dump(out, open(os.path.join(HERE, 'combine.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
