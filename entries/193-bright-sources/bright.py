"""Entry 193: do bright radio sources disturb the rotation measures of the SPICE-RACS sources near them?

The rule is frozen in the Workbench (section 193, "the rule, frozen first") before any rotation measure was set beside a bright
source.  Why: Entry 190 left a 1-2 rad/m^2 excess of |RRM| around bright northern galaxies, carried by the less-well-measured
sources and strongest at the declinations ASKAP sees lowest, and read it as a possible instrumental effect.  If sidelobes or
leakage from a bright source corrupt the rotation measures of faint sources near it, the cluster test of Entries 176-180 is
exposed too: clusters hold bright radio galaxies, and the doubled scatter at 0.5-1 R500 lies a few arcminutes from them.  This
test measures the effect on the field sky, away from clusters, and then reruns Entry 176's test without the sight lines near
bright sources.

Data (git-ignored under data/), all used before; nothing new is downloaded:
  data/spice-racs-dr2/spice-racs.dr2.fits.gz   SPICE-RACS DR2 (Thomson et al. 2026), CSIRO DAP csiro:64891, 4,968,301,262 bytes,
      sha256 a1a2f3c1d12a8a8b3aa8526d74b8e0115054f610e2e4186108f0f068005d0053; read through Entry 171's caches
      entries/171-spice-faraday-redshift/work/spice_rm.npz (rows passing the four flags) and work/extra.npz (the same rows'
      total_I_flux and polint; explore.py extra).
  data/erass1-clusters/erass1cl_primary_v3.2.fits, data/mcxc/table.tsv, data/psz2/HFI_PCCS_SZ-union_R2.08.fits.gz: the 10,151
      clusters of Entry 180 (Entry 176's eRASS1 list plus Entry 179's MCXC and PSZ2 list).
cluster_rm.py (Entry 176) and other_half.py (Entry 179) are copied unchanged from entries/180-cluster-faraday-background/.

Rule, in brief (section 193 has the full text):
  Sight lines  Entry 176's sample: merged sources at |b| >= 20 deg with dRM = RM - median RM of at least 10 others within 3 deg.
               Used here if x >= 2 (at least 2 theta500 from every one of the 10,151 clusters) and not bright themselves.
  Bright       merged sources whose brightest component has total_I_flux >= 0.3 Jy, any latitude.
  Distance     y = angle in arcmin from a sight line to the nearest bright source.
  Statistic    V = (1.4826 MAD of dRM)^2 - mean e^2 (Entry 176) for P: 1.5 <= y < 8; also Q: 8-15 and a profile.
  Null         the bright list turned in Galactic longitude by 500 angles drawn uniformly in 10-350 deg (seed 20261193);
               y and V recomputed; t = (V - mean)/sd; excess = V - mean.
  Decision     decide() below.
  Consequence  Entry 176's test (eRASS1, ranges A, B, C, and 0.5-1 R500; its seed and 500 rotations) with and without the sight
               lines that are bright or lie within 8 arcmin of a bright source.

Run from the repository root:
  .venv/bin/python -I entries/193-bright-sources/bright.py synthetic   # synthetic rotation measures; reads no RM
  .venv/bin/python -I entries/193-bright-sources/bright.py run         # the test; writes results.json
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cluster_rm as c      # noqa: E402  Entry 176's, unchanged
import other_half as oh     # noqa: E402  Entry 179's, unchanged

ROOT = c.ROOT
EXTRA = os.path.join(ROOT, 'entries', '171-spice-faraday-redshift', 'work', 'extra.npz')
D2R = np.pi / 180
CFG = dict(seed=20261193, nrot=500, s_bright=0.3, s_strong=1.0, P=[1.5, 8.0], Q=[8.0, 15.0], profile=[1.5, 4.0, 8.0, 15.0, 30.0],
           ymax=30.0, x_clear=2.0, dec_low=15.0, e_split=1.5, limit=30.0, min_P=100, excl_arcmin=8.0,
           c1_edges=[[0.0, 1.0], [1.0, 2.0], [2.0, 4.0], [0.5, 1.0]])


# ---------------------------------------------------------------- data
def load(synthetic=False):
    rows, src, info = c.load_spice()
    X = np.load(EXTRA)
    assert len(X['total_I_flux']) == len(rows['row_src']), 'extra.npz does not match spice_rm.npz'
    if synthetic:                                    # no rotation measure is used: dRM is drawn later
        src['rm'] = np.zeros_like(src['rm'])
    n = len(src['e'])
    F = np.full(n, -np.inf); np.maximum.at(F, rows['row_src'], X['total_I_flux'])
    PI = np.full(n, -np.inf); np.maximum.at(PI, rows['row_src'], X['polint'])
    info.update(bright_sources=int((F >= CFG['s_bright']).sum()), strong_sources=int((F >= CFG['s_strong']).sum()))
    return src, F, PI, info


def sample_idx(src):
    """Entry 176's sample (cluster_rm.sample), also returning the source indices kept."""
    idx = np.nonzero(np.abs(src['b']) >= c.CFG['bcut'])[0]
    med, nn = c.foreground(src, idx, c.CFG['fg_radius'], c.CFG['min_neigh'])
    ok = np.isfinite(med)
    k = idx[ok]
    return k, src['rm'][k] - med[ok]


def all_clusters():
    e1, i1 = c.load_clusters()
    e2, i2 = oh.load_clusters()
    cl = {k: np.concatenate([e1[k], e2[k]]) for k in ('l', 'b', 'th', 'z', 'm500')}
    return cl, e1, dict(erass1=i1['kept'], other_half=i2['clusters'], total=int(len(cl['z'])))


# ---------------------------------------------------------------- distance to the nearest bright source
def nearest_bright(sl_vec, bl, bb, shift=0.0):
    tree = cKDTree(c.gal_unit(np.mod(bl + shift, 360.0), bb))
    d, j = tree.query(sl_vec, k=1, distance_upper_bound=c.chord(CFG['ymax'] / 60.0))
    ok = np.isfinite(d)
    y = np.full(len(d), np.inf); y[ok] = 2 * np.arcsin(np.clip(d[ok] / 2, 0, 1)) / D2R * 60.0
    j = np.where(ok, j, -1)
    return y, j


def V(D, E, m):
    return c.V_of(D[m], E[m]) if m.sum() >= 20 else np.nan


KEYS = ['P', 'Q'] + ['prof%d' % i for i in range(len(CFG['profile']) - 1)] + \
       ['P_low_elev', 'P_high_elev', 'P_e_high', 'P_e_low', 'P_pi_faint', 'P_pi_bright', 'P_strong', 'P_moderate']
DIFFS = {'elevation (low - high)': ('P_low_elev', 'P_high_elev'), 'polarized flux (faint - bright half)': ('P_pi_faint', 'P_pi_bright'),
         'nearest bright source (>= 1 Jy minus 0.3-1 Jy)': ('P_strong', 'P_moderate'), 'error (e > 1.5 minus e <= 1.5)': ('P_e_high', 'P_e_low')}


def stats(y, jb, D, E, G, Fb):
    p0, p1 = CFG['P']; q0, q1 = CFG['Q']
    inP = (y >= p0) & (y < p1)
    strong = np.zeros(len(y), bool); ok = jb >= 0; strong[ok] = Fb[jb[ok]] >= CFG['s_strong']
    masks = {'P': inP, 'Q': (y >= q0) & (y < q1)}
    pe = CFG['profile']
    for i in range(len(pe) - 1):
        masks['prof%d' % i] = (y >= pe[i]) & (y < pe[i + 1])
    for k, g in G.items():
        masks['P_' + k] = inP & g
    masks['P_strong'] = inP & strong; masks['P_moderate'] = inP & ~strong
    return {k: V(D, E, masks[k]) for k in KEYS}, {k: int(masks[k].sum()) for k in KEYS}


def test(D, E, sl_vec, G, bl, bb, Fb, nrot, seed, log=print):
    y, jb = nearest_bright(sl_vec, bl, bb)
    real, nreal = stats(y, jb, D, E, G, Fb)
    g = np.random.default_rng(seed)
    nulls = {k: np.empty(nrot) for k in KEYS}; ncount = {k: np.empty(nrot) for k in KEYS}
    for i in range(nrot):
        yr, jr = nearest_bright(sl_vec, bl, bb, shift=g.uniform(10.0, 350.0))
        s, n = stats(yr, jr, D, E, G, Fb)
        for k in KEYS:
            nulls[k][i] = s[k]; ncount[k][i] = n[k]
    out = {}
    for k in KEYS:
        v = nulls[k][np.isfinite(nulls[k])]
        mu, sd = float(v.mean()), float(v.std(ddof=1))
        ex = real[k] - mu
        out[k] = dict(n=nreal[k], null_n_mean=float(ncount[k].mean()), V=real[k], null_mean=mu, null_sd=sd, t=float(ex / sd),
                      excess=float(ex), upper95=float(ex + 1.645 * sd))
    for name, (a, b) in DIFFS.items():
        v = nulls[a] - nulls[b]; v = v[np.isfinite(v)]
        mu, sd = float(v.mean()), float(v.std(ddof=1))
        dx = (real[a] - real[b]) - mu
        out[name] = dict(difference_of_excesses=float(dx), sd=sd, t=float(dx / sd))
    log('P: n %d, V %.1f, null %.1f +- %.1f, t %+.2f, excess %+.1f, 95%% upper %+.1f' % (
        out['P']['n'], out['P']['V'], out['P']['null_mean'], out['P']['null_sd'], out['P']['t'], out['P']['excess'], out['P']['upper95']))
    return out, y


def decide(R):
    P = R['P']
    if P['n'] < CFG['min_P']:
        return dict(outcome='not tested (fewer than 100 sight lines in P)')
    t, up = P['t'], P['upper95']
    if t >= 3:
        o = 'seen: bright sources raise the scatter near them'
    elif t <= -3:
        o = 'seen, reversed: less scatter near bright sources'
    elif abs(t) < 2 and up < CFG['limit']:
        o = 'not seen: any excess within 1.5-8 arcmin is below %d rad^2/m^4 at 95%%' % CFG['limit']
    else:
        o = 'unresolved'
    out = dict(outcome=o, t=t, excess=P['excess'], upper95=up)
    if t >= 3:
        te = R['elevation (low - high)']['t']; tp = R['polarized flux (faint - bright half)']['t']
        out['cause'] = ('instrumental: stronger for fainter neighbours or at low elevation (>= 2 sd)' if (te >= 2 or tp >= 2)
                        else 'cause open: neither fainter neighbours nor low elevation carry more of it (< 2 sd)')
    return out


# ---------------------------------------------------------------- the pipeline
def build(src, F, PI, D_override=None):
    k, D = sample_idx(src)
    if D_override is not None:
        D = D_override(k)
    E = src['e'][k]
    cl, cl176, cinfo = all_clusters()
    tree = cKDTree(c.gal_unit(src['l'][k], src['b'][k]))
    x, _ = c.scaled_distance(tree, len(k), cl)
    use = (x >= CFG['x_clear']) & (F[k] < CFG['s_bright'])
    bright = np.nonzero(F >= CFG['s_bright'])[0]
    return dict(k=k, D=D, E=E, x=x, use=use, bright=bright, cl176=cl176, cinfo=cinfo)


def groups_for(src, PI, ku, inP_real):
    G = dict(low_elev=src['dec'][ku] >= CFG['dec_low'], e_high=src['e'][ku] > CFG['e_split'])
    G['high_elev'] = ~G['low_elev']; G['e_low'] = ~G['e_high']
    pi = PI[ku]
    thr = float(np.median(pi[inP_real])) if inP_real.any() else float(np.median(pi))
    G['pi_faint'] = pi < thr; G['pi_bright'] = ~G['pi_faint']
    return {k: G[k] for k in ('low_elev', 'high_elev', 'e_high', 'e_low', 'pi_faint', 'pi_bright')}, thr


def bright_test(src, F, PI, B, nrot, seed, log=print):
    ku = B['k'][B['use']]
    D, E = B['D'][B['use']], B['E'][B['use']]
    vec = c.gal_unit(src['l'][ku], src['b'][ku])
    bl, bb, Fb = src['l'][B['bright']], src['b'][B['bright']], F[B['bright']]
    y0, _ = nearest_bright(vec, bl, bb)
    G, thr = groups_for(src, PI, ku, (y0 >= CFG['P'][0]) & (y0 < CFG['P'][1]))
    R, y = test(D, E, vec, G, bl, bb, Fb, nrot, seed, log=log)
    R['pi_threshold_Jy'] = thr
    R['field_V'] = c.V_of(D[~np.isfinite(y)], E[~np.isfinite(y)])
    return R


def consequence_176(src, F, B, log=print):
    """Entry 176's frozen statistic on its eRASS1 clusters, with and without the sight lines near bright sources."""
    k, D, E = B['k'], B['D'], B['E']
    S = dict(l=src['l'][k], b=src['b'][k], d=D, e=E)
    vec = c.gal_unit(S['l'], S['b'])
    yall, _ = nearest_bright(vec, src['l'][B['bright']], src['b'][B['bright']])
    # the nearest bright source other than itself: a bright sight line finds itself at y = 0
    selfb = F[k] >= CFG['s_bright']
    keep = (~selfb) & ~(yall < CFG['excl_arcmin'])
    out = {}
    for name, sel in (('as_entry_176', np.ones(len(k), bool)), ('without_bright_and_8arcmin', keep)):
        Sx = {q: v[sel] for q, v in S.items()}
        r, _, _ = c.profile_test(Sx, B['cl176'], CFG['c1_edges'], c.CFG['nrot'], c.CFG['seed'], log=log, label=name)
        out[name] = dict(n_sources=int(sel.sum()), ranges=dict(zip(['A', 'B', 'C', 'A_outer_0.5_1'], r)))
    return out


def run():
    t0 = time.time()
    src, F, PI, info = load()
    B = build(src, F, PI)
    info.update(sample=int(len(B['k'])), used=int(B['use'].sum()), clusters=B['cinfo'])
    print('counts', json.dumps(info), flush=True)
    R = bright_test(src, F, PI, B, CFG['nrot'], CFG['seed'])
    dec = decide(R)
    print('decision', json.dumps(dec), flush=True)
    C1 = consequence_176(src, F, B)
    out = dict(counts=info, cfg=CFG, results=R, decision=dec, consequence_176=C1, seconds=round(time.time() - t0))
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    print('done in %d s' % (time.time() - t0))


# ---------------------------------------------------------------- synthetic rotation measures (no RM is read)
def synthetic():
    t0 = time.time()
    src, F, PI, info = load(synthetic=True)
    res = []
    for inj in (0.0, 30.0, 80.0):
        for sky in range(3):
            g = np.random.default_rng(1000 + sky)
            def fake(k, g=g):
                s = 8.2 / (1.4826 * 0.7407)                # Student t (4 dof): MAD = 0.7407 scale; 1.4826 MAD = 8.2 rad/m^2
                return s * g.standard_t(4, size=len(k)) + src['e'][k] * g.standard_normal(len(k))
            B = build(src, F, PI, D_override=fake)
            if inj > 0:
                ku = B['k'][B['use']]
                y0, _ = nearest_bright(c.gal_unit(src['l'][ku], src['b'][ku]), src['l'][B['bright']], src['b'][B['bright']])
                inP = (y0 >= CFG['P'][0]) & (y0 < CFG['P'][1])
                Du = B['D'][B['use']]
                Du[inP] += np.sqrt(inj) * g.standard_normal(inP.sum())
                B['D'][np.nonzero(B['use'])[0]] = Du
            R = bright_test(src, F, PI, B, 200, CFG['seed'] + sky, log=lambda s: None)
            d = decide(R)
            res.append(dict(injected=inj, sky=sky, n_P=R['P']['n'], t=round(R['P']['t'], 2), excess=round(R['P']['excess'], 1),
                            null_sd=round(R['P']['null_sd'], 1), upper95=round(R['P']['upper95'], 1), outcome=d['outcome']))
            print(json.dumps(res[-1]), flush=True)
    out = dict(note='SPICE-RACS positions, errors and fluxes; rotation measures replaced by a Student t (4 dof) field of '
                    '1.4826 MAD = 8.2 rad/m^2 plus Gaussian noise of each source\'s error; 200 rotations each; no RM read',
               counts=info, runs=res, seconds=round(time.time() - t0))
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1, default=float)


if __name__ == '__main__':
    {'run': run, 'synthetic': synthetic}[sys.argv[1]]()
