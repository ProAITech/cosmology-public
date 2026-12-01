"""Entry 188, post hoc (after the frozen decision; changes nothing in it).

1. Noise level.  The rule's level of D compares 1.4826 MAD of D with the root mean square error.  For errors of different sizes
   the MAD of pure noise falls below the rms, so a negative noise-removed variance is expected even with no real scatter.
   Here pure noise is drawn with each component's own e_D (2,000 draws), giving the sigma that no real scatter would give,
   and the intrinsic scatter s that, added in quadrature to every component, reproduces the observed sigma (with a 95% upper
   limit from bootstrapping the components).
2. The tail.  The MAD ignores the components with |D - median| > 5 e_D (7% of sample Z).  Does that fraction change with
   redshift?  The fraction in the rule's eight redshift bins, a weighted least-squares slope against mean log10(1+z), and the
   same slope for 1,000 shuffles of z within the rule's cells.

Reads data/lotss-dr2-rm/rmcat.tsv and Entry 176's component cache through two_band.py (same match and sample).  Writes
posthoc.json.  Run from the repository root:  .venv/bin/python -I entries/188-two-band-faraday/posthoc.py
"""
import importlib.util
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('two_band', os.path.join(HERE, 'two_band.py'))
tb = importlib.util.module_from_spec(spec); spec.loader.exec_module(tb)

L, info = tb.load_lotss()
C = tb.load_components()
li, cj, sep, _ = tb.match(L, C)
S = tb.build(L, C, li, cj)
M = tb.sub(S, np.abs(S['b']) >= tb.CFG['bcut'])
Z = tb.sub(M, np.isfinite(M['z']) & (M['z'] > 0))
d, e, z = Z['D'], Z['e'], Z['z']
n = len(d)
rng = np.random.default_rng(20261188 + 500)

# 1. noise level
obs = float(tb.sig_mad(d))
noise = tb.sig_mad(e * rng.standard_normal((2000, n)))
grid = np.arange(0, 3.001, 0.01)


def sig_for(s, k=400):
    return float(np.mean(tb.sig_mad(np.sqrt(e ** 2 + s ** 2) * rng.standard_normal((k, n)))))


curve = np.array([sig_for(s) for s in grid])
s_hat = float(np.interp(obs, curve, grid)) if obs > curve[0] else 0.0
boot = np.array([tb.sig_mad(d[rng.integers(0, n, n)]) for _ in range(2000)])
obs95 = float(np.percentile(boot, 95))
s95 = float(np.interp(obs95, curve, grid)) if obs95 > curve[0] else 0.0

# 2. the tail
dev = np.abs(d - np.median(d)) > 5 * e
K = tb.CFG['nbins']
idx = np.argsort(z, kind='stable')


def tail_fit(zz):
    o = np.argsort(zz, kind='stable')
    xs, fs, es = [], [], []
    for k in range(K):
        q = o[tb.jsround(k * n / K):tb.jsround((k + 1) * n / K)]
        f = dev[q].mean()
        xs.append(float(np.log10(1 + zz[q]).mean())); fs.append(float(f)); es.append(float(np.sqrt(max(f * (1 - f), 1 / len(q)) / len(q))))
    return xs, fs, es, tb.wls(xs, fs, es)['b']


xs, fs, es, b = tail_fit(z)
cell = tb.cells_for(Z)
groups = [np.nonzero(cell == c)[0] for c in np.unique(cell)]
R = np.random.default_rng(20261188 + 507)
null = []
for _ in range(1000):
    z2 = z.copy()
    for g in groups:
        z2[g] = z[g][R.permutation(len(g))]
    null.append(tail_fit(z2)[3])
null = np.array(null)
out = dict(note='post hoc, after the frozen decision of Entry 188; changes nothing in it', n=int(n), lotss_sha256=info['sha256'],
           noise=dict(observed_sigma=obs, pure_noise_sigma=float(noise.mean()), pure_noise_sd=float(noise.std(ddof=1)),
                      rms_error=float(np.sqrt((e ** 2).mean())), intrinsic_scatter=s_hat, intrinsic_scatter_95=s95,
                      observed_sigma_95=obs95),
           tail=dict(fraction=float(dev.mean()), count=int(dev.sum()), bins_x=xs, bins_fraction=fs, bins_err=es, slope=float(b),
                     null_mean=float(null.mean()), null_sd=float(null.std(ddof=1)), t=float((b - null.mean()) / null.std(ddof=1))))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
print(json.dumps(out['noise']))
print('tail: %d of %d (%.3f); bins %s; slope %+.3f, null %+.3f +- %.3f, t %+.2f' % (
    dev.sum(), n, dev.mean(), [round(f, 3) for f in fs], b, null.mean(), null.std(ddof=1), out['tail']['t']))
