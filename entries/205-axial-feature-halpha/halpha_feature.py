"""Workbench Entry 205: is the rotation feature at the Fermi bubbles' base in nearby ionized gas?

Entry 197 (post hoc) found a feature right on the Galaxy's axis: at |l| = 3-9 deg and |b| = 15-33 deg the rotation at l ~ +6 is
about 55 rad/m^2 lower than at l ~ -6, north and south alike: the symmetry of a current along the axis.  It could equally be
rotation in nearby ionized gas: the zeta Oph HII region (Sh 2-27, l = 6.3, b = +23.6, about 0.1-0.2 kpc away) lies on the
northern half.  Rotation in gas that is ionized and nearby is traced by its Halpha emission; rotation by an axial current near
the Galactic centre (n_e ~ 3e-3 over ~ 2.6 kpc: an emission measure of ~ 0.02 pc cm^-6, about 0.01 R) leaves none.

Sample: Entry 197's sources (SPICE-RACS DR2 merged per source, Magellanic Clouds masked), l folded to (-180, 180].
Window W: 3 <= |l| < 9, 15 <= |b| < 33 (Entry 197's post hoc feature), four quadrants (sign l, sign b), six 3-deg rows in |b|.
Halpha: I at each source (Finkbeiner 2003 composite, HEALPix nside 512, Galactic, nested; Rayleigh).  In each row, pooled over
the four quadrants, sources with I >= the row's median are 'bright', the rest 'faint' (so latitude is matched).
Statistic: F(S) = [m(+,+) - m(-,+) + m(+,-) - m(-,-)] / 4, m the median RM of subset S in a quadrant (rows pooled).
F_all, F_faint, F_bright, D = F_bright - F_faint.  s = sign(F_all).
Errors: (i) bootstrap, 1,000 resamples of sources within quadrant x row x half; (ii) the same window about false centres
l0 = 75 + 7.5 k (Entry 197's 29), each needing >= 10 sources in every quadrant x half.  For F_faint and D, sd = the larger of
the two; the false centres' mean is the null for each.
Decision (t_D = s (D - mu_D) / sd_D; f = s (F_faint - mu_F) / sd_F):
  not tested: fewer than 10 sources in any quadrant x half of W, or fewer than 12 usable false centres;
  'carried by Halpha-bright gas (nearby ionized gas)': t_D >= 2 and s F_faint < s F_bright / 2;
  'present where Halpha is faint (not visible ionized gas)': t_D < 2, f >= 2 and s F_faint >= s F_bright / 2;
  otherwise unresolved.
Reported: the Halpha contrast in W (the same combination of median I); Spearman rho(RM, I) in each quadrant; F north and south
alone for each half; F_all without sources within 10 deg of zeta Oph.

Data: data/spice-racs-dr2/ through Entry 171's cache (see entries/197-bubble-current/bubble_current.py);
      data/halpha-finkbeiner2003/lambda_halpha_fwhm06_0512.fits (Finkbeiner 2003, ApJS 146, 407; LAMBDA,
      https://lambda.gsfc.nasa.gov/data/foregrounds/halpha/lambda_halpha_fwhm06_0512.fits, 12,594,240 bytes,
      sha256 0768cb79f20adb0080004e10a8b3671f53a79a8f1d1cf0a2f0faec654c742099, fetched 7 December 2026).
Run from the repository root:
  .venv/bin/python -I entries/205-axial-feature-halpha/halpha_feature.py synthetic   # synthetic Halpha; no map value is read
  .venv/bin/python -I entries/205-axial-feature-halpha/halpha_feature.py run
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '197-bubble-current'))
import bubble_current as bc                              # noqa: E402
CFG = dict(seed=20261205, l_in=3.0, l_out=9.0, b_lo=15.0, b_hi=33.0, row=3.0, nboot=1000, min_n=10, min_null=12,
           null_centres=[75.0 + 7.5 * k for k in range(29)], zoph=(6.28, 23.59, 10.0), nsyn=20)
MAP = os.path.join(ROOT, 'data', 'halpha-finkbeiner2003', 'lambda_halpha_fwhm06_0512.fits')


def window(lr, b):
    al, ab = np.abs(lr), np.abs(b)
    return (al >= CFG['l_in']) & (al < CFG['l_out']) & (ab >= CFG['b_lo']) & (ab < CFG['b_hi'])


def labels(lr, b, I):
    """quadrant (0: (-,-) 1: (-,+) 2: (+,-) 3: (+,+)), row, bright flag, for window sources."""
    quad = (lr >= 0).astype(int) * 2 + (b >= 0).astype(int)
    row = ((np.abs(b) - CFG['b_lo']) // CFG['row']).astype(int)
    bright = np.zeros(len(I), bool)
    for r in np.unique(row):
        m = row == r
        bright[m] = I[m] >= np.median(I[m])
    return quad, row, bright


def F_of(rm, quad, sel=None):
    sel = np.ones(len(rm), bool) if sel is None else sel
    m = [np.median(rm[sel & (quad == k)]) if (sel & (quad == k)).sum() else np.nan for k in range(4)]
    return (m[3] - m[1] + m[2] - m[0]) / 4.0, m


def stats(rm, quad, bright):
    Fa, _ = F_of(rm, quad); Ff, _ = F_of(rm, quad, ~bright); Fb, _ = F_of(rm, quad, bright)
    return dict(F_all=float(Fa), F_faint=float(Ff), F_bright=float(Fb), D=float(Fb - Ff))


def counts_ok(quad, bright):
    return min(int(((quad == k) & (bright == h)).sum()) for k in range(4) for h in (False, True)) >= CFG['min_n']


def bootstrap(rm, quad, row, bright, rng):
    key = quad * 100 + row * 2 + bright
    groups = [np.nonzero(key == g)[0] for g in np.unique(key)]
    out = []
    for _ in range(CFG['nboot']):
        idx = np.concatenate([g[rng.integers(0, len(g), len(g))] for g in groups])
        out.append(stats(rm[idx], quad[idx], bright[idx]))
    return {k: float(np.std([o[k] for o in out], ddof=1)) for k in ('F_all', 'F_faint', 'F_bright', 'D')}


def at_centre(l360, b, rm, I, l0):
    lr = (l360 - l0 + 180.0) % 360.0 - 180.0
    w = window(lr, b)
    quad, row, bright = labels(lr[w], b[w], I[w])
    return w, lr[w], quad, row, bright


def evaluate(l360, b, rm, I, rng):
    w, lr, quad, row, bright = at_centre(l360, b, rm, I, 0.0)
    R = dict(n_window=int(w.sum()), n_cells={'%d%s' % (k, 'b' if h else 'f'): int(((quad == k) & (bright == h)).sum()) for k in range(4) for h in (False, True)})
    R.update(stats(rm[w], quad, bright))
    R['boot_sd'] = bootstrap(rm[w], quad, row, bright, rng)
    nul = []
    for l0 in CFG['null_centres']:
        wn, _, qn, rn, bn = at_centre(l360, b, rm, I, l0)
        if counts_ok(qn, bn):
            nul.append(stats(rm[wn], qn, bn))
    R['null_n'] = len(nul)
    for k in ('F_all', 'F_faint', 'F_bright', 'D'):
        v = np.array([o[k] for o in nul]) if nul else np.array([np.nan])
        R['null_mean_' + k] = float(v.mean()); R['null_sd_' + k] = float(v.std(ddof=1)) if len(v) > 1 else np.nan
    s = np.sign(R['F_all']) or 1.0
    sdD = max(R['boot_sd']['D'], R['null_sd_D']); sdF = max(R['boot_sd']['F_faint'], R['null_sd_F_faint'])
    R['sign'] = float(s); R['sd_D'] = float(sdD); R['sd_F_faint'] = float(sdF)
    R['t_D'] = float(s * (R['D'] - R['null_mean_D']) / sdD)
    R['f_faint'] = float(s * (R['F_faint'] - R['null_mean_F_faint']) / sdF)
    R['counts_ok'] = counts_ok(quad, bright)
    return R, (w, lr, quad, row, bright)


def decide(R):
    if not R['counts_ok'] or R['null_n'] < CFG['min_null']:
        return 'not tested'
    s = R['sign']
    if R['t_D'] >= 2 and s * R['F_faint'] < s * R['F_bright'] / 2:
        return 'carried by Halpha-bright gas (nearby ionized gas)'
    if R['t_D'] < 2 and R['f_faint'] >= 2 and s * R['F_faint'] >= s * R['F_bright'] / 2:
        return 'present where Halpha is faint (not visible ionized gas)'
    return 'unresolved'


def load():
    src = bc.sources()
    l360, b = src['l'] % 360.0, src['b']
    keep = (np.abs(b) >= bc.CFG['bmin']) & (np.abs(b) < bc.CFG['bmax']) & ~bc.masked(l360, b)
    return l360[keep], b[keep], src['rm'][keep], src['e'][keep]


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    l360, b, rm, e = load()
    out = dict(config=CFG, n_sources=int(len(rm)))
    if mode == 'synthetic':
        # Synthetic Halpha (no map value is read): falls with latitude, lognormal scatter.  The window's real RMs are shuffled
        # across the four quadrants within each row (removing the feature), then a feature of F = -27.5 is injected:
        #   far:  every source at l > 0 in W gets -55 rad/m^2, unrelated to Halpha;
        #   near: sources at l > 0 with |l| < 6 in W (an 'HII region', a quarter of W) get Halpha x 5 and -70 rad/m^2;
        #   none: no feature.
        res = {}
        lr0 = (l360 + 180.0) % 360.0 - 180.0
        w0 = window(lr0, b)
        row0 = ((np.abs(b) - CFG['b_lo']) // CFG['row']).astype(int)
        for model in ('none', 'far', 'near'):
            dec = []; rows = []
            for k in range(CFG['nsyn']):
                I = 2.0 * np.exp(-(np.abs(b) - 15.0) / 10.0) * np.exp(0.6 * rng.standard_normal(len(b)))
                r = rm.copy()
                for rr in np.unique(row0[w0]):
                    m = np.nonzero(w0 & (row0 == rr))[0]
                    r[m] = r[rng.permutation(m)]
                plus = w0 & (lr0 > 0)
                if model == 'far':
                    r[plus] -= 55.0
                elif model == 'near':
                    hii = plus & (np.abs(lr0) < 6.0)
                    r[hii] -= 70.0; I[hii] *= 5.0
                R, _ = evaluate(l360, b, r, I, rng)
                d = decide(R); dec.append(d)
                rows.append([R['F_all'], R['F_faint'], R['F_bright'], R['t_D'], R['f_faint'], R['sd_D'], R['sd_F_faint']])
            a = np.array(rows)
            res[model] = dict(decisions={d: dec.count(d) for d in set(dec)},
                              median=dict(zip(['F_all', 'F_faint', 'F_bright', 't_D', 'f_faint', 'sd_D', 'sd_F_faint'], [float(v) for v in np.median(a, 0)])))
            print(model, res[model], flush=True)
        out['synthetic'] = res
        out['n_window'] = int(w0.sum())
    else:
        import healpy as hp
        hmap = hp.read_map(MAP, nest=True)
        I = hmap[hp.ang2pix(512, l360, b, lonlat=True, nest=True)]
        R, (w, lr, quad, row, bright) = evaluate(l360, b, rm, I, rng)
        out['primary'] = R; out['decision'] = decide(R)
        rep = {}
        Iw, rmw, bw = I[w], rm[w], b[w]
        FH, mH = F_of(Iw, quad)
        rep['halpha_contrast_R'] = dict(F=float(FH), quadrant_medians_R=[float(v) for v in mH],
                                        row_medians_R=[float(np.median(Iw[row == r])) for r in range(6)])
        from scipy.stats import spearmanr
        rep['spearman_rm_halpha'] = {name: dict(zip(('rho', 'p', 'n'), (lambda x: (float(x[0]), float(x[1]), int((quad == k).sum())))(spearmanr(rmw[quad == k], Iw[quad == k]))))
                                     for k, name in enumerate(('l-,b-', 'l-,b+', 'l+,b-', 'l+,b+'))}
        hemi = {}
        for name, hb in (('north', 1), ('south', 0)):
            for half, sel in (('all', np.ones(len(rmw), bool)), ('faint', ~bright), ('bright', bright)):
                mp = np.median(rmw[sel & (quad == 2 + hb)]); mm = np.median(rmw[sel & (quad == hb)])
                hemi['%s_%s' % (name, half)] = float((mp - mm) / 2)
        rep['by_hemisphere'] = hemi
        l0, b0, rad = CFG['zoph']
        cosd = np.sin(np.radians(bw)) * np.sin(np.radians(b0)) + np.cos(np.radians(bw)) * np.cos(np.radians(b0)) * np.cos(np.radians(lr - l0))
        far_z = cosd < np.cos(np.radians(rad))
        Fz, _ = F_of(rmw, quad, far_z)
        rep['without_zeta_oph_10deg'] = dict(F_all=float(Fz), n_removed=int((~far_z).sum()))
        rep['median_halpha_bright_faint_R'] = [float(np.median(Iw[bright])), float(np.median(Iw[~bright]))]
        out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ('synthetic', 'config')}, default=float)[:3000])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
