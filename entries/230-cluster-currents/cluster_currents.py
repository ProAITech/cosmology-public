# -*- coding: utf-8 -*-
"""Workbench Entry 230: do galaxy clusters carry currents, or fields ordered across the whole cluster?

Entries 176-180 and 224 found the Faraday rotation of sight lines inside R500 raised by cluster gas: a field of about 2 uG that
reverses on scales of 10-100 kpc (tangled).  A plasma-universe cluster would also carry an organised component: a current
threading the cluster (Birkeland currents of 1e17-1e19 A in Peratt's models), whose azimuthal field rotates sight lines on the
two sides of the current's axis in opposite senses, or a field coherent across the cluster, which rotates them all alike.  A
tangled field with reversals below ~100 kpc does neither for sight lines hundreds of kpc apart.

Test: pairs of sight lines inside R500 of the same cluster, at least 2' apart.  The product of their foreground-subtracted
rotation measures, averaged over pairs on opposite sides of the cluster centre (position angles 120-180 deg apart), is negative
for a current through the cluster whatever the axis, positive for a coherent field, and zero for a tangled one.  The same mean
over all pairs is positive for a coherent field.  The rule is frozen in the Workbench (section 230) before any rotation measure
is set beside a pair.

Data (git-ignored, from the repository root), as in Entries 176, 179, 180 and 224:
  data/spice-racs-dr2/spice-racs.dr2.fits.gz (through Entry 171's cache), Entry 176's sample: |b| >= 20 deg, dRM against the
      median of the other sources within 3 deg (at least 10).
  data/possum-anderson2024/table.tsv, Entry 224's new sources (no SPICE-RACS row within 10"), dRM against the median of the
      other POSSUM sources within 1 deg (at least 10).
  Clusters: Entry 180's 10,151 (eRASS1 data/erass1-clusters/erass1cl_primary_v3.2.fits; MCXC data/mcxc/table.tsv; PSZ2
      data/psz2/HFI_PCCS_SZ-union_R2.08.fits.gz).  Gas: Entry 176's beta model (beta 2/3, r_c = 0.2 R500) holding the eRASS1
      median gas fraction of M500 inside R500.
Run from the repository root:
  .venv/bin/python -I entries/230-cluster-currents/cluster_currents.py sample      # positions only; pairs, templates, rotations
  .venv/bin/python -I entries/230-cluster-currents/cluster_currents.py synthetic   # synthetic skies; reads no rotation measure
  .venv/bin/python -I entries/230-cluster-currents/cluster_currents.py run         # the frozen test; writes results.json
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in ('176-cluster-faraday-profile', '179-cluster-faraday-other-half', '180-cluster-faraday-background', '224-possum-clusters'):
    sys.path.insert(0, os.path.join(ROOT, 'entries', p))
import cluster_rm as c          # noqa: E402  (Entry 176)
import background as bg         # noqa: E402  (Entry 180)
import possum_clusters as pc    # noqa: E402  (Entry 224)

CFG = dict(sep_min_arcmin=2.0, opp_deg=120.0, same_deg=60.0, clip=3.0, nrot=500, seed=20261230, min_opp=40,
           rc_frac=0.2, core_frac=0.1, norient=300, nz=400, zext=3.0, kpc_pc=1000.0)
KPC, MSUN, MP, MUE = 3.0857e21, 1.989e33, 1.6726e-24, 1.17
B_I17 = 6.4815                  # uG at 1 kpc from a line current of 1e17 A (mu0 I / 2 pi r)
WORK = os.path.join(HERE, 'work')


# ------------------------------------------------------------------------------------------------ sight lines and clusters
def sightlines(values=False):
    """Entry 176's SPICE-RACS sample and Entry 224's new POSSUM sources.  With values=False only positions and errors are read
    into the returned arrays (the neighbour counts that decide membership use positions only)."""
    _, src, _ = c.load_spice()
    idx = np.nonzero(np.abs(src['b']) >= c.CFG['bcut'])[0]
    tree = cKDTree(c.unit(src['ra'], src['dec']))
    if values:
        med, nn = c.foreground(src, idx, c.CFG['fg_radius'], c.CFG['min_neigh'], tree)
        ok = np.isfinite(med); dS = src['rm'][idx][ok] - med[ok]
    else:
        nn = np.array([len(L) - 1 for L in tree.query_ball_point(c.unit(src['ra'][idx], src['dec'][idx]), c.chord(c.CFG['fg_radius']))])
        ok = nn >= c.CFG['min_neigh']; dS = None
    kS = idx[ok]
    T = pc.read_table(values); P = pc.merge(T, values); new = pc.new_flag(P)
    lp, bp = c.galactic(P['ra'], P['dec'])
    trp = cKDTree(c.unit(P['ra'], P['dec']))
    nnp = np.array([len(L) - 1 for L in trp.query_ball_point(c.unit(P['ra'], P['dec']), c.chord(pc.CFG['fg_radius']))])
    if values:
        dP = pc.prepare(P, 'peakRM'); okp = new & np.isfinite(dP) & np.isfinite(P['e'])
    else:
        okp = new & (nnp >= pc.CFG['min_neigh']) & np.isfinite(P['e'])
    D = dict(l=np.r_[src['l'][kS], lp[okp]], b=np.r_[src['b'][kS], bp[okp]], e=np.r_[src['e'][kS], P['e'][okp]],
             cat=np.r_[np.zeros(len(kS), int), np.ones(okp.sum(), int)])
    if values:
        D['d'] = np.r_[dS, dP[okp]]
    return D


def clusters():
    from astropy.io import fits
    cl, info = bg.all_clusters()
    with fits.open(c.CLUSTERS, memmap=True) as h:
        d = h[1].data
        z, pcont, r500 = np.asarray(d['BEST_Z'], float), np.asarray(d['PCONT'], float), np.asarray(d['R500'], float)
        m500, mgas = np.asarray(d['M500'], float), np.asarray(d['MGAS500'], float)
    ok = np.isfinite(z) & np.isfinite(r500) & (pcont < 0.5) & (z >= 0.05) & (r500 > 0)
    fg = mgas[ok] * 1e11 / (m500[ok] * 1e13); fg_med = float(np.nanmedian(fg[np.isfinite(fg) & (fg > 0)]))
    DA = c.ang_diam_Mpc(cl['z']) * 1000.0                                # kpc
    cl['DA'] = DA; cl['r500'] = cl['th'] * c.D2R * DA                    # kpc
    rc = CFG['rc_frac'] * cl['r500']; X = 1.0 / CFG['rc_frac']
    cl['rc'] = rc
    cl['n0'] = fg_med * cl['m500'] * 1e13 * MSUN / (4 * np.pi * MUE * MP * (rc * KPC) ** 3 * (X - np.arctan(X)))
    cl['p_behind'] = np.exp(-(cl['z'] / 1.085) ** 1.2)                  # Entry 176's radio-source redshift distribution
    info['gas_fraction_median'] = fg_med
    return cl, info


# ------------------------------------------------------------------------------------------------ pairs
def frame(cl, k):
    ck = c.gal_unit(cl['l'][k:k + 1], cl['b'][k:k + 1])[0]
    e1 = np.cross([0.0, 0.0, 1.0], ck); e1 /= np.linalg.norm(e1); e2 = np.cross(ck, e1)
    return ck, e1, e2


def pairs_for(V, x, which, cl, shift=0.0):
    """All pairs of sight lines inside R500 of the same cluster, >= sep_min apart.  Returns arrays: i, j, cluster, separation
    (arcmin), position-angle difference (deg), projected offsets of i and j in kpc (for the templates)."""
    ins = np.nonzero(x < 1)[0]
    order = np.argsort(which[ins], kind='stable'); ins = ins[order]; w = which[ins]
    starts = np.r_[0, np.nonzero(np.diff(w))[0] + 1, len(w)]
    out = {k: [] for k in ('i', 'j', 'k', 'sep', 'dth', 'xi', 'yi', 'xj', 'yj')}
    for a, bnd in zip(starts[:-1], starts[1:]):
        if bnd - a < 2:
            continue
        k = w[a]; mem = ins[a:bnd]
        ck = c.gal_unit(np.array([np.mod(cl['l'][k] + shift, 360.0)]), np.array([cl['b'][k]]))[0]
        e1 = np.cross([0.0, 0.0, 1.0], ck); e1 /= np.linalg.norm(e1); e2 = np.cross(ck, e1)
        X = V[mem] @ e1 * cl['DA'][k]; Y = V[mem] @ e2 * cl['DA'][k]; pa = np.arctan2(Y, X)
        for p in range(len(mem)):
            for q in range(p + 1, len(mem)):
                s = np.degrees(2 * np.arcsin(min(1.0, np.linalg.norm(V[mem[p]] - V[mem[q]]) / 2))) * 60
                if s < CFG['sep_min_arcmin']:
                    continue
                d = np.degrees(abs((pa[p] - pa[q] + np.pi) % (2 * np.pi) - np.pi))
                for key, val in zip(out, (mem[p], mem[q], k, s, d, X[p], Y[p], X[q], Y[q])):
                    out[key].append(val)
    return {k: np.array(v) for k, v in out.items()}


def rotations(D, cl, nrot, seed):
    """Pair lists and the sight lines inside R500 for the real clusters and for nrot rotations in Galactic longitude (positions
    only); cached in work/."""
    os.makedirs(WORK, exist_ok=True)
    f = os.path.join(WORK, f'pairs_{nrot}_{seed}_{len(D["l"])}.npz')
    if os.path.exists(f):
        z = np.load(f, allow_pickle=True); return z['real'].item(), list(z['rot'])
    tree = cKDTree(c.gal_unit(D['l'], D['b'])); V = c.gal_unit(D['l'], D['b'])
    x, which = c.scaled_distance(tree, len(D['l']), cl)
    real = pairs_for(V, x, which, cl); real['ins'] = np.nonzero(x < 1)[0]; real['which'] = which; real['x'] = x
    g = np.random.default_rng(seed); rot = []; t0 = time.time()
    for r in range(nrot):
        sh = g.uniform(10.0, 350.0)
        xr, wr = c.scaled_distance(tree, len(D['l']), cl, shift=sh)
        P = pairs_for(V, xr, wr, cl, shift=sh)
        rot.append(dict(i=P['i'], j=P['j'], k=P['k'], dth=P['dth'], sep=P['sep'], ins=np.nonzero(xr < 1)[0], shift=sh))
        if r % 50 == 0:
            print('rotation', r, round(time.time() - t0), 'pairs', len(P['i']), flush=True)
    np.savez(f, real=np.array(real, dtype=object), rot=np.array(rot, dtype=object))
    return real, rot


# ------------------------------------------------------------------------------------------------ templates
def rm_current(cl, k, X, Y, axes, I17=1.0):
    """RM (rad/m^2) of sight lines at sky offsets (X, Y) kpc behind cluster k, for a line current I17 x 1e17 A along each axis."""
    R5 = cl['r500'][k]; zz = np.linspace(-CFG['zext'] * R5, CFG['zext'] * R5, CFG['nz']); dz = zz[1] - zz[0]
    a = CFG['core_frac'] * R5
    P = np.stack(np.broadcast_arrays(X[:, None], Y[:, None], zz[None, :]), -1)             # (n, nz, 3)
    ne = cl['n0'][k] / (1 + (P ** 2).sum(-1) / cl['rc'][k] ** 2)
    out = np.empty((len(axes), len(X)))
    for m, ax in enumerate(axes):
        s = P @ ax; rv = P - s[..., None] * ax; rho = np.linalg.norm(rv, axis=-1) + 1e-9
        Bphi = I17 * B_I17 * np.where(rho >= a, 1.0 / rho, rho / a ** 2)
        rhat = rv / rho[..., None]
        BZ = Bphi * (ax[0] * rhat[..., 1] - ax[1] * rhat[..., 0])
        out[m] = 0.812 * (ne * BZ).sum(-1) * dz * CFG['kpc_pc'] / (1 + cl['z'][k]) ** 2
    return out


def column(cl, k, X, Y):
    R5 = cl['r500'][k]; zz = np.linspace(-CFG['zext'] * R5, CFG['zext'] * R5, CFG['nz']); dz = zz[1] - zz[0]
    ne = cl['n0'][k] / (1 + (X[:, None] ** 2 + Y[:, None] ** 2 + zz[None, :] ** 2) / cl['rc'][k] ** 2)
    return ne.sum(-1) * dz * CFG['kpc_pc']                               # cm^-3 pc


def templates(P, cl, seed):
    """Per pair: <RM_i RM_j> over random current axes (I = 1e17 A) and over random coherent-field directions (B = 1 uG), times the
    chance that both sources lie behind the cluster.  Also returns, per cluster, a bank of member RMs for injections."""
    g = np.random.default_rng(seed)
    axes = g.normal(size=(CFG['norient'], 3)); axes /= np.linalg.norm(axes, axis=1)[:, None]
    Tc = np.zeros(len(P['i'])); Tb = np.zeros(len(P['i'])); bank = {}
    for k in np.unique(P['k']):
        m = np.nonzero(P['k'] == k)[0]
        ids = np.unique(np.r_[P['i'][m], P['j'][m]])
        pos = {}
        for q in m:
            pos[P['i'][q]] = (P['xi'][q], P['yi'][q]); pos[P['j'][q]] = (P['xj'][q], P['yj'][q])
        X = np.array([pos[i][0] for i in ids]); Y = np.array([pos[i][1] for i in ids])
        RM = rm_current(cl, k, X, Y, axes)                                    # (norient, n)
        N = column(cl, k, X, Y) * 0.812 / (1 + cl['z'][k]) ** 2               # RM per uG along the line of sight
        bank[int(k)] = dict(ids=ids, RM=RM, N=N)
        ix = {i: n for n, i in enumerate(ids)}; pb2 = cl['p_behind'][k] ** 2
        for q in m:
            a, b = ix[P['i'][q]], ix[P['j'][q]]
            Tc[q] = np.mean(RM[:, a] * RM[:, b]) * pb2
            Tb[q] = N[a] * N[b] / 3.0 * pb2
    return Tc, Tb, bank


# ------------------------------------------------------------------------------------------------ statistic
def stat(d, i, j, dth, ins_all):
    """Winsorised products p = c_i c_j, c = dRM clipped at CFG['clip'] x 1.4826 MAD of all sight lines inside R500 (ins_all).
    Primary: the self-normalised sum Z = sum p / sqrt(sum p^2) over a class of pairs, whose spread does not depend on how many
    pairs a rotated cluster list happens to catch.  The mean product is kept for the conversion to amperes and microgauss."""
    s = 1.4826 * np.median(np.abs(d[ins_all] - np.median(d[ins_all])))
    cc = np.clip(d, -CFG['clip'] * s, CFG['clip'] * s)
    pr = cc[i] * cc[j]
    opp = dth >= CFG['opp_deg']; same = dth < CFG['same_deg']; allp = np.ones(len(pr), bool)
    out = dict(clip=float(CFG['clip'] * s))
    for key, m in (('opp', opp), ('all', allp), ('same', same)):
        n = int(m.sum()); out['n_' + key] = n
        out[key] = float(pr[m].sum() / np.sqrt((pr[m] ** 2).sum())) if n else np.nan
        out['mean_' + key] = float(pr[m].mean()) if n else np.nan
        out['scale_' + key] = float(np.sqrt((pr[m] ** 2).sum()) / n) if n else np.nan     # mean product per unit of Z
    return out


def evaluate(d, real, rot):
    R = stat(d, real['i'], real['j'], real['dth'], real['ins'])
    N = [stat(d, r['i'], r['j'], r['dth'], r['ins']) for r in rot]
    out = dict(real=R)
    for key in ('opp', 'all', 'same'):
        v = np.array([n[key] for n in N]); v = v[np.isfinite(v)]
        out[key] = dict(Z=R[key], null_mean=float(v.mean()), null_sd=float(v.std(ddof=1)), t=float((R[key] - v.mean()) / v.std(ddof=1)),
                        n=R['n_' + key], null_n_mean=float(np.mean([n['n_' + key] for n in N])), mean_product=R['mean_' + key],
                        null_usable=int(len(v)))
    return out


def decide(E):
    if E['real']['n_opp'] < CFG['min_opp']:
        return 'not tested: fewer than %d opposite-side pairs' % CFG['min_opp']
    to, ta = E['opp']['t'], E['all']['t']
    if to <= -3:
        return 'a current-like field: opposite sides of clusters rotate oppositely (t_opp <= -3)'
    if ta >= 3 and to > -2:
        return 'a field ordered across the cluster: sight lines hundreds of kpc apart rotate alike (t_all >= +3)'
    if abs(to) < 2 and ta < 2:
        return 'no order on cluster scales: the field is tangled below the pairs\' separations (|t_opp| < 2, t_all < 2)'
    return 'unresolved'


def bounds(E, Tc, Tb, real):
    """95% bounds.  A current through every cluster shifts the opposite-side mean product by -kappa I^2, a coherent field shifts
    the all-pair mean product by +lambda B^2 (kappa, lambda from the templates over the real pairs).  The bound in Z units,
    (shift beyond the null mean, floored at 0) + 1.645 null sd, is turned into a mean product with the real pairs' scale."""
    opp = real['dth'] >= CFG['opp_deg']
    kap = -float(np.mean(Tc[opp]))                     # (rad/m^2)^2 per (1e17 A)^2, positive
    lam = float(np.mean(Tb))                           # (rad/m^2)^2 per uG^2
    zc = max(E['opp']['null_mean'] - E['opp']['Z'], 0.0) + 1.645 * E['opp']['null_sd']
    zb = max(E['all']['Z'] - E['all']['null_mean'], 0.0) + 1.645 * E['all']['null_sd']
    s_cur, s_coh = zc * E['real']['scale_opp'], zb * E['real']['scale_all']
    return dict(kappa_opp=kap, lambda_all=lam, current_95_1e17A=float(np.sqrt(s_cur / kap)) if kap > 0 else None,
                coherent_95_uG=float(np.sqrt(s_coh / lam)))


# ------------------------------------------------------------------------------------------------ modes
def sample():
    D = sightlines(False); cl, info = clusters()
    real, rot = rotations(D, cl, CFG['nrot'], CFG['seed'])
    Tc, Tb, _ = templates(real, cl, CFG['seed'] + 1)
    opp = real['dth'] >= CFG['opp_deg']
    kz = real['k']
    out = dict(sightlines=dict(spice=int((D['cat'] == 0).sum()), possum_new=int((D['cat'] == 1).sum())), clusters=info,
               pairs=dict(all=int(len(real['i'])), opposite=int(opp.sum()), same=int((real['dth'] < CFG['same_deg']).sum()),
                          clusters=int(len(np.unique(kz))), sep_arcmin_q=[float(q) for q in np.quantile(real['sep'], [0.1, 0.5, 0.9])],
                          sep_kpc_q=[float(q) for q in np.quantile(real['sep'] / 60 * c.D2R * cl['DA'][kz], [0.1, 0.5, 0.9])],
                          z_median=float(np.median(cl['z'][kz])), m500_median_1e13=float(np.median(cl['m500'][kz])),
                          types=[int(((D['cat'][real['i']] + D['cat'][real['j']]) == t).sum()) for t in range(3)]),
               rotations=dict(n=len(rot), pairs_mean=float(np.mean([len(r['i']) for r in rot])), pairs_sd=float(np.std([len(r['i']) for r in rot])),
                              opposite_mean=float(np.mean([(r['dth'] >= CFG['opp_deg']).sum() for r in rot]))),
               templates=dict(kappa_opp_per_1e17A_sq=-float(np.mean(Tc[opp])), lambda_all_per_uG_sq=float(np.mean(Tb)),
                              rms_rm_current_1e17=float(np.sqrt(np.mean(np.abs(Tc)))), rms_rm_coherent_1uG=float(np.sqrt(np.mean(Tb)))))
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def synth_sky(D, g, sig_f, fg_map, fg_rms, cl, inR500_real, which_real, bank, I17=0.0, Bc=0.0):
    """Synthetic dRM: white field scatter, the real errors, a small-scale correlated foreground (fg_map scaled to fg_rms), the
    tangled cluster term of Entry 176's mass relation inside R500 (independent between sight lines), and optional injections."""
    import healpy as hp
    d = g.normal(0, 1, len(D['l'])) * np.sqrt(sig_f ** 2 + D['e'] ** 2)
    if fg_rms > 0:
        d += fg_rms * hp.get_interp_val(fg_map, D['l'], D['b'], lonlat=True)
    amp = np.where(inR500_real, 105.5 * (cl['m500'][np.maximum(which_real, 0)] / 25.4) ** 0.86, 0.0)
    d += g.normal(0, 1, len(d)) * np.sqrt(amp)
    if I17 or Bc:
        for k, B in bank.items():
            behind = g.uniform(size=len(B['ids'])) < cl['p_behind'][k]
            add = np.zeros(len(B['ids']))
            if I17:
                add += I17 * B['RM'][g.integers(0, B['RM'].shape[0])] * g.choice([-1, 1])
            if Bc:
                add += Bc * g.uniform(-1, 1) * B['N']
            d[B['ids']] += add * behind
    return d


def fg_maps(n, seed, nside=1024):
    """Unit-rms Gaussian skies with C_l ~ l^-2.5 above l = 90 (structure below ~2 deg, what a 1-3 deg median leaves), 5' beam."""
    import healpy as hp
    ell = np.arange(3 * nside); cl_ = np.zeros(len(ell)); cl_[2:] = ell[2:] ** -2.5 * (1 - np.exp(-(ell[2:] / 90.0) ** 4))
    maps = []
    np.random.seed(seed)
    for _ in range(n):
        m = hp.synfast(cl_, nside, fwhm=np.radians(5 / 60))
        maps.append(m / m.std())
    return maps


def synthetic():
    D = sightlines(False); cl, _ = clusters()
    real, rot = rotations(D, cl, CFG['nrot'], CFG['seed'])
    rot = rot[:100]
    ins_real = np.zeros(len(D['l']), bool); ins_real[real['ins']] = True
    Tc, Tb, bank = templates(real, cl, CFG['seed'] + 1)
    maps = fg_maps(6, CFG['seed'] + 3)
    g = np.random.default_rng(CFG['seed'] + 5); res = {}
    cases = [('null', 0, 0), ('current_3e17', 3, 0), ('current_1e18', 10, 0), ('coherent_0.03uG', 0, 0.03), ('coherent_0.1uG', 0, 0.1)]
    for sig_f, fg in ((6.0, 3.0), (9.0, 6.0)):
        for name, I17, Bc in cases:
            ntr = 30 if name == 'null' else 15
            tt = []; dec = {}; bd = []
            for tr in range(ntr):
                d = synth_sky(D, g, sig_f, maps[tr % len(maps)], fg, cl, ins_real, real['which'], bank, I17, Bc)
                E = evaluate(d, real, rot)
                tt.append([E['opp']['t'], E['all']['t'], E['same']['t']]); o = decide(E).split(':')[0]; dec[o] = dec.get(o, 0) + 1
                B_ = bounds(E, Tc, Tb, real); bd.append([B_['current_95_1e17A'] or np.nan, B_['coherent_95_uG']])
            tt = np.array(tt); bd = np.array(bd, float)
            key = f'field{sig_f}_fg{fg}_{name}'
            res[key] = dict(trials=ntr, outcomes=dec, t_opp_mean=float(tt[:, 0].mean()), t_opp_sd=float(tt[:, 0].std()), t_all_mean=float(tt[:, 1].mean()),
                            t_all_sd=float(tt[:, 1].std()), t_same_mean=float(tt[:, 2].mean()),
                            current_95_median_1e17A=float(np.nanmedian(bd[:, 0])), coherent_95_median_uG=float(np.nanmedian(bd[:, 1])))
            print(key, json.dumps(res[key]), flush=True)
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    D = sightlines(True); cl, info = clusters()
    real, rot = rotations(D, cl, CFG['nrot'], CFG['seed'])
    Tc, Tb, _ = templates(real, cl, CFG['seed'] + 1)
    E = evaluate(D['d'], real, rot)
    out = dict(config=CFG, sightlines=int(len(D['d'])), evaluation=E, decision=decide(E), bounds=bounds(E, Tc, Tb, real))
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    {'sample': sample, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
