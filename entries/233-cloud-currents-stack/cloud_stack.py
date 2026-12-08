# -*- coding: utf-8 -*-
"""Workbench Entry 233: do star-forming clouds carry currents along their spines as a rule?  A sign-free stack over six clouds.

Entries 161, 162, 166, 217 and 218 tested Orion A, Perseus and California one at a time: steps at the spines of 24-35 rad/m^2 in NVSS
(a current of 5-7e15 A at 0.03 cm^-3), not decided on SPICE-RACS, excluded fivefold on Perseus's VLA grid, and largely the Galaxy's
own gradient across Orion A and California.  The Ledger's item "currents along star-forming clouds" stays open because each test
was of one cloud.  A current along a cloud wraps a field around it, and the line-of-sight component flips across the spine: a step
in rotation measure on top of the Galaxy's smooth gradients, with a sign set by the current's direction.  If clouds carry currents
as a rule, the steps show across many clouds, whatever their signs.

Clouds and spines: positions.py (SFD dust only).  Kept if the dust's axis ratio is at least 1.5, the window holds at least 150
  sources and at least 30 null placements survive: Orion B, California, Lupus, Corona Australis, Chamaeleon I and Musca (Taurus and
  Ophiuchus fail the axis ratio).  Orion A and Perseus are fitted for a reported stack only.
Sources: SPICE-RACS DR2 merged per source (Entry 174's loader), as in Entries 166 and 218; window |s| <= L/2 + 1 deg,
  0.05 < |d| <= 6 deg; rotation measures within 5 unscaled MADs of the window's median.
Fit (per frame): weighted least squares, weights 1/(e^2 + sigma^2), sigma iterated from the residuals in 6 passes (Entry 166):
  RM = c0 + c1 d + c2 s + A_in sgn(d) [|d| <= 2 deg] + A_out sgn(d) [2 < |d| <= 6 deg].  A_in is the step at the spine.
Per-cloud null: the same frame at the positions.py placements (dl = +-10 to +-60 deg in 2.5, db = -4, 0, +4; |b| >= 5; > 8 deg from
  every listed cloud; at least half the real window's sources): mean mu_i and sd sigma_i of A_in.
Statistic: S = sum over the six clouds of ((A_in,i - mu_i)/sigma_i)^2, sign-free.  Null of S: 20,000 draws taking one placement per
  cloud at random (seed 20261233).  p_S = (1 + #(S_null >= S)) / 20,001.
Typical step: A0 such that a step of +-A0 (random sign per cloud) added to null draws gives S_sim <= S in 5% of 20,000 draws: the
  95% upper bound A0_95.  As a current along the spine, A0 = 1.653e-13 n_e I (line current, uniform electrons; Entry 161), so
  I = 6.05e12 A0 / n_e A; at 0.03 cm^-3, 2.0e14 A per rad/m^2.  Entry 161's size: A0 = 24.8 rad/m^2 (5e15 A at 0.03 cm^-3).
Orientation check: each spine turned about its midpoint by the same angle, 45 to 135 deg in steps of 15 (7 angles), refitted on its
  own window, S_rot computed with the real orientation's mu_i and sigma_i; p_rot = (1 + #(S_rot >= S)) / 8.
Decision:  p_S <= 0.003 and p_rot <= 0.125 (S above every turned stack): steps on the spines as a rule (a current or a field bent
  around the clouds; Entry 166's outer zones would then be needed to tell which).  p_S <= 0.003 and p_rot > 0.125: steps, but not
  tied to the spines' direction (regional structure).  p_S > 0.05 and A0_95 < 12.4 rad/m^2 (half Entry 161's size, 2.5e15 A at
  0.03 cm^-3): no step at the spines as a rule (not seen).  Otherwise unresolved.
Reported: each cloud's A_in, (A_in - mu)/sigma and implied current at 0.03 and 0.1 cm^-3; the stack with Orion A and Perseus added
  (their own placements); the same stack for A_out; the six clouds' formal-error z values.
Mode 'synthetic' (no rotation measure read): a Gaussian random sky (C_l ~ l^-2.5 above l ~ 30, 3 arcmin beam) scaled to 12 rad/m^2
  rms, white scatter 6 rad/m^2 and the real errors, at the real positions; a step A0 sgn(d) within |d| <= 6 deg of each of the six real
  spines with random signs, A0 = 0, 12.4 or 24.8; 10 skies each, the full rule (null from each sky's own placements).
Data: SPICE-RACS DR2 through entries/171-spice-faraday-redshift/work/spice_rm.npz; data/sfd-ebv/lambda_sfd_ebv.fits (positions.py).
Run from the repository root:  .venv/bin/python -I entries/233-cloud-currents-stack/cloud_stack.py synthetic | run
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import positions as PO   # noqa: E402
import healpy as hp      # noqa: E402

CFG = dict(min_src=150, min_null=30, clip=5.0, passes=6, inner=2.0, nboot=20000, seed=20261233, rot=[45, 60, 75, 90, 105, 120, 135],
           not_seen=12.4, a_entry161=24.8, k_I=1.0 / 1.653e-13, p_seen=0.003, p_ns=0.05, p_rot=0.125, nsyn=10, syn_amp=[0.0, 12.4, 24.8],
           syn_rms=12.0, syn_white=6.0)
PRIMARY = ['orib', 'cal', 'lup', 'cra', 'cha', 'mus']
REPORTED = ['oria', 'per']


def wls(X, y, e, passes):
    sig = np.std(y)
    for _ in range(passes):
        w = 1.0 / (e ** 2 + sig ** 2)
        Xw = X * np.sqrt(w)[:, None]; yw = y * np.sqrt(w)
        c, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        r = y - X @ c
        sig = float(np.sqrt(max(np.mean(r ** 2 - e ** 2), 1e-6)))
    w = 1.0 / (e ** 2 + sig ** 2); C = np.linalg.inv((X * w[:, None]).T @ X)
    return c, np.sqrt(np.diag(C)), sig


def fit_frame(l, b, rm, e, idx, mid, pa, L):
    s, d = PO.frame_coords(l[idx], b[idx], mid, pa)
    w = PO.window(s, d, L); s, d, y, ee = s[w], d[w], rm[idx][w], e[idx][w]
    med = np.median(y); mad = np.median(np.abs(y - med)); k = np.abs(y - med) <= CFG['clip'] * mad
    s, d, y, ee = s[k], d[k], y[k], ee[k]
    inn = np.abs(d) <= CFG['inner']
    X = np.column_stack([np.ones(len(y)), d, s, np.sign(d) * inn, np.sign(d) * (~inn)])
    c, ec, sig = wls(X, y, ee, CFG['passes'])
    return dict(A_in=float(c[3]), e_in=float(ec[3]), A_out=float(c[4]), e_out=float(ec[4]), n=int(len(y)), sigma=sig)


def nearby(l, b, mid, pad=12.0):
    return np.nonzero((np.abs(b - mid[1]) <= pad) & (np.abs(((l - mid[0] + 180) % 360) - 180) <= 20 / max(np.cos(np.radians(abs(mid[1]) + pad)), 0.2)))[0]


def setup():
    sp = PO.spines(); rows, src, info = PO.q.load_spice(); P = PO.placements(sp, src)
    keep = {}
    for k in PRIMARY + REPORTED:
        S = sp[k]; ok = S['elongation'] >= PO.CFG['min_elong'] and len(P[k]['real']) >= CFG['min_src'] and len(P[k]['nulls']) >= CFG['min_null']
        keep[k] = ok
    return sp, src, P, keep, info


def cloud_fits(sp, src, P, rm, keys):
    out = {}
    for k in keys:
        S = sp[k]; l, b, e = src['l'], src['b'], src['e']
        real = fit_frame(l, b, rm, e, nearby(l, b, S['mid']), S['mid'], S['pa_deg'], S['length_deg'])
        nul = [fit_frame(l, b, rm, e, nearby(l, b, n['mid']), n['mid'], S['pa_deg'], S['length_deg']) for n in P[k]['nulls']]
        a_null = np.array([x['A_in'] for x in nul]); ao_null = np.array([x['A_out'] for x in nul])
        rot = []
        for ang in CFG['rot']:
            rot.append(fit_frame(l, b, rm, e, nearby(l, b, S['mid']), S['mid'], S['pa_deg'] + ang, S['length_deg'])['A_in'])
        out[k] = dict(real=real, null_A_in=a_null, null_A_out=ao_null, mu=float(a_null.mean()), sd=float(a_null.std(ddof=1)),
                      mu_out=float(ao_null.mean()), sd_out=float(ao_null.std(ddof=1)), rot_A_in=rot)
    return out


def stack(F, keys, g, which='A_in'):
    nulls = [F[k]['null_A_in'] if which == 'A_in' else F[k]['null_A_out'] for k in keys]
    mu = np.array([F[k]['mu'] if which == 'A_in' else F[k]['mu_out'] for k in keys])
    sd = np.array([F[k]['sd'] if which == 'A_in' else F[k]['sd_out'] for k in keys])
    A = np.array([F[k]['real'][which] for k in keys])
    S = float((((A - mu) / sd) ** 2).sum())
    draws = np.stack([nl[g.integers(0, len(nl), CFG['nboot'])] for nl in nulls], axis=1)
    Sn = (((draws - mu) / sd) ** 2).sum(axis=1)
    p = float((1 + (Sn >= S).sum()) / (1 + len(Sn)))
    return S, p, Sn, draws, mu, sd


def bound(S, draws, mu, sd, g):
    grid = np.arange(0.0, 60.01, 0.25); out = None
    for a0 in grid:
        sg = g.choice([-1.0, 1.0], size=draws.shape)
        Ss = (((draws - mu + sg * a0) / sd) ** 2).sum(axis=1)
        if np.mean(Ss <= S) <= 0.05:
            out = float(a0); break
    return out


def evaluate(sp, src, P, rm, keys_primary, keys_rep, seed):
    g = np.random.default_rng(seed)
    F = cloud_fits(sp, src, P, rm, keys_primary + keys_rep)
    S, pS, Sn, draws, mu, sd = stack(F, keys_primary, g)
    A0 = bound(S, draws, mu, sd, g)
    Srot = []
    for j, ang in enumerate(CFG['rot']):
        Ar = np.array([F[k]['rot_A_in'][j] for k in keys_primary]); Srot.append(float((((Ar - mu) / sd) ** 2).sum()))
    prot = float((1 + sum(x >= S for x in Srot)) / (1 + len(Srot)))
    R = dict(S=S, p_S=pS, S_null_mean=float(Sn.mean()), S_null_sd=float(Sn.std()), A0_95=A0, S_rot=Srot, p_rot=prot,
             clouds={k: dict(A_in=F[k]['real']['A_in'], e_in_formal=F[k]['real']['e_in'], A_out=F[k]['real']['A_out'], n=F[k]['real']['n'],
                             sigma_fit=F[k]['real']['sigma'], null_mu=F[k]['mu'], null_sd=F[k]['sd'], n_null=int(len(F[k]['null_A_in'])),
                             z=(F[k]['real']['A_in'] - F[k]['mu']) / F[k]['sd'], z_formal=F[k]['real']['A_in'] / F[k]['real']['e_in'],
                             I_1e15_at_0p03=abs(F[k]['real']['A_in']) * CFG['k_I'] / 0.03 / 1e15, I_1e15_at_0p1=abs(F[k]['real']['A_in']) * CFG['k_I'] / 0.1 / 1e15,
                             rot_A_in=F[k]['rot_A_in']) for k in keys_primary + keys_rep})
    R['decision'] = decide(R)
    if keys_rep:
        S8, p8, *_ = stack(F, keys_primary + keys_rep, g); R['with_orion_a_perseus'] = dict(S=S8, p_S=p8)
    So, po, *_ = stack(F, keys_primary, g, 'A_out'); R['outer_zone'] = dict(S=So, p_S=po)
    R['A0_95_current_1e15_at_0p03'] = None if A0 is None else A0 * CFG['k_I'] / 0.03 / 1e15
    return R


def decide(R):
    if R['p_S'] <= CFG['p_seen']:
        return ('steps on the spines as a rule (a current or a field bent around the clouds)' if R['p_rot'] <= CFG['p_rot']
                else 'steps, but not tied to the spines\' direction (regional structure)')
    if R['p_S'] > CFG['p_ns'] and R['A0_95'] is not None and R['A0_95'] < CFG['not_seen']:
        return 'not seen: no step at the spines as a rule; currents of Entry 161\'s size excluded'
    return 'unresolved'


def synthetic():
    sp, src, P, keep, info = setup()
    keys = [k for k in PRIMARY if keep[k]]
    print('kept', keys, {k: keep[k] for k in PRIMARY + REPORTED}, flush=True)
    ell = np.arange(3 * 1024); cl = np.zeros(len(ell)); cl[2:] = ell[2:] ** -2.5 * (1 - np.exp(-(ell[2:] / 30.0) ** 2))
    np.random.seed(CFG['seed'] + 1); g = np.random.default_rng(CFG['seed'] + 2); res = {}
    for a0 in CFG['syn_amp']:
        outs = []; Ss = []; ps = []; bs = []
        for t in range(CFG['nsyn']):
            m = hp.synfast(cl, 1024, fwhm=np.radians(3 / 60)); m *= CFG['syn_rms'] / m.std()
            rm = hp.get_interp_val(m, src['l'], src['b'], lonlat=True) + g.normal(0, 1, len(src['l'])) * np.sqrt(CFG['syn_white'] ** 2 + src['e'] ** 2)
            for k in keys:
                S = sp[k]; idx = nearby(src['l'], src['b'], S['mid'])
                s, d = PO.frame_coords(src['l'][idx], src['b'][idx], S['mid'], S['pa_deg'])
                w = (np.abs(s) <= S['length_deg'] / 2 + PO.CFG['spad']) & (np.abs(d) <= PO.CFG['wmax'])
                rm[idx[w]] += a0 * g.choice([-1, 1]) * np.sign(d[w])
            R = evaluate(sp, src, P, rm, keys, [], CFG['seed'] + 10 + t)
            outs.append(R['decision']); Ss.append(R['S']); ps.append(R['p_S']); bs.append(R['A0_95'])
            print(a0, t, round(R['S'], 2), R['p_S'], R['A0_95'], R['p_rot'], R['decision'][:40], flush=True)
        res[str(a0)] = dict(outcomes={o: outs.count(o) for o in set(outs)}, S=Ss, p_S=ps, A0_95=bs,
                            null_sd_median=None)
    json.dump(dict(kept=keys, results=res), open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    sp, src, P, keep, info = setup()
    keys = [k for k in PRIMARY if keep[k]]; rep = [k for k in REPORTED if keep[k]]
    R = evaluate(sp, src, P, src['rm'], keys, rep, CFG['seed'])
    R.update(kept=keys, reported=rep, spice=info)
    json.dump(R, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in R.items() if k != 'clouds'}, indent=1))
    for k, c in R['clouds'].items():
        print(k, {kk: (round(v, 2) if isinstance(v, float) else v) for kk, v in c.items() if kk != 'rot_A_in'})


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}[sys.argv[1]]()
