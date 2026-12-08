"""Workbench Entry 208: does the Magellanic Bridge's rotation follow its gas?

Entry 192 tested the Bridge's coherent field (Kaczmarek et al. 2017: about -7 rad/m^2, a field pointing away from us) on
SPICE-RACS DR2 with a geometric strip: D = -5.98 against rotated strips at +2.79 +- 7.25 (t = -1.21), unresolved.  The excess
matched the claim, but 11% of strips elsewhere were as negative, because the Galaxy's own rotation structure at these latitudes
is as large.  Entry 192 named the decider: if the rotation is the Bridge's, it follows the Bridge's gas sight line by sight line,
and a random patch of sky does not.

Frame (Entry 192's): the great circle through the SMC (l, b = 302.80, -44.30) and the LMC (280.47, -32.75); s along it from the
SMC, x across it.  Box: 0 < s < s_LMC, |x| <= 8 deg, more than 2.5 deg from the SMC's centre and 7 deg from the LMC's; |b| >= 20.
Sources: Entry 171's SPICE-RACS rows (the same 333,174 rows as Entry 192), merged per source.
Template: T(s, x) = the HI4PI column N_HI (1e21 cm^-2) at the point (s, x) of the real frame.  The Bridge dominates its structure.
Statistic: k in a robust (Huber) fit RM = a + b s + c x + k T(s, x) over the box's sources.
Null: the whole configuration turned in Galactic longitude by 200 angles uniform in 45-315 deg (seed 20261208), keeping
latitudes; in each, the sources' own (s, x) are read against the same template T(s, x) (the Bridge's gas pattern laid on other
sky), and k is refitted.  t = (k - mean)/sd.  Claim: k_claim = -7 / (median T on Entry 192's strip - median T in its off bands).
Decision: fewer than 150 box sources: not tested.  t <= -3: the rotation follows the Bridge's gas, with the claimed sign (a field
pointing away); of the claimed size if |k - mean - k_claim| <= 2 sd.  t >= +3: follows it, with the opposite sign.  |t| < 2 and
k - mean - 3 sd > k_claim: does not follow it; the claimed coefficient excluded at 3 sd.  Otherwise unresolved.
Reported: Spearman rho of the plane residual with T in the box, against the same rotations; k from N_HI read at each source's
own position (Milky Way and Bridge, real frame only); k on the SMC and LMC halves of the box.

Data: data/hi4pi/NHI_HPX.fits (HI4PI Collaboration 2016, A&A 594, A116; NASA LAMBDA,
      https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI/NHI_HPX.fits; size and checksum in the README);
      SPICE-RACS DR2 through entries/171-spice-faraday-redshift/work/spice_rm.npz (see entries/197-bubble-current/bubble_current.py).
Run from the repository root:
  .venv/bin/python -I entries/208-bridge-hi/bridge_hi.py tracer      # the template alone; no RM read
  .venv/bin/python -I entries/208-bridge-hi/bridge_hi.py synthetic   # synthetic RMs at the real positions
  .venv/bin/python -I entries/208-bridge-hi/bridge_hi.py run
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '197-bubble-current'))
import bubble_current as bc                              # noqa: E402
CFG = dict(smc=(302.80, -44.30), lmc=(280.47, -32.75), x_box=8.0, x_on=2.5, x_off=(3.5, 8.0), r_smc=2.5, r_lmc=7.0, bmin=20.0,
           nnull=200, dl=(45.0, 315.0), seed=20261208, min_box=150, claim=-7.0, nsyn=4, nnull_syn=100)
MAP = os.path.join(ROOT, 'data', 'hi4pi', 'NHI_HPX.fits')


def unit(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], axis=-1)


def frame(dl):
    S = unit(CFG['smc'][0] + dl, CFG['smc'][1]); L = unit(CFG['lmc'][0] + dl, CFG['lmc'][1])
    P = np.cross(S, L); P /= np.linalg.norm(P); T = np.cross(P, S)
    sL = np.degrees(np.arctan2(L @ T, L @ S))
    return S, L, P, T, sL


def place(v, F):
    S, L, P, T, sL = F
    x = np.degrees(np.arcsin(np.clip(v @ P, -1, 1))); s = np.degrees(np.arctan2(v @ T, v @ S))
    out = (v @ S > np.cos(np.radians(CFG['r_smc']))) | (v @ L > np.cos(np.radians(CFG['r_lmc'])))
    box = (~out) & (s > 0) & (s < sL) & (np.abs(x) <= CFG['x_box'])
    return box, s, x


def sky_of(s, x, F):
    S, L, P, T, sL = F
    s, x = np.radians(s), np.radians(x)
    return np.cos(x)[:, None] * (np.cos(s)[:, None] * S + np.sin(s)[:, None] * T) + np.sin(x)[:, None] * P


class Template:
    def __init__(self):
        import healpy as hp
        from astropy.io import fits
        h = fits.open(MAP, memmap=True)
        hdr = h[1].header
        self.nside = int(hdr['NSIDE']); self.nest = str(hdr.get('ORDERING', 'RING')).upper().startswith('NEST')
        d = h[1].data                                    # explicit index scheme: place each NHI at its HPXINDEX
        self.m = np.zeros(12 * self.nside ** 2)
        self.m[np.asarray(d['HPXINDEX'], np.int64)] = np.asarray(d['NHI'], float)
        self.coord = str(hdr.get('COORDSYS', 'G'))
        self.hp = hp
        self.F0 = frame(0.0)

    def at_sky(self, v):
        th = np.arccos(np.clip(v[:, 2], -1, 1)); ph = np.arctan2(v[:, 1], v[:, 0])
        return self.m[self.hp.ang2pix(self.nside, th, ph, nest=self.nest)] / 1e21

    def T(self, s, x):
        return self.at_sky(sky_of(s, x, self.F0))


def huber_fit(X, y, c=1.345, it=60):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(it):
        r = y - X @ beta; sc = 1.4826 * np.median(np.abs(r - np.median(r))) or 1.0
        u = np.abs(r) / (c * sc); w = np.where(u <= 1, 1.0, 1.0 / u)
        nb = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
        if np.allclose(nb, beta, atol=1e-7):
            break
        beta = nb
    return beta


def k_of(v, rm, F, Tm, sub=None):
    box, s, x = place(v, F)
    if sub is not None:
        box &= sub(s, F[4])
    if box.sum() < 10:
        return np.nan, int(box.sum()), None
    t = Tm.T(s[box], x[box])
    X = np.c_[np.ones(box.sum()), s[box], x[box], t]
    beta = huber_fit(X, rm[box])
    return float(beta[3]), int(box.sum()), (box, s, x, t, beta)


def spearman_resid(rm, aux):
    from scipy.stats import spearmanr
    box, s, x, t, beta = aux
    X = np.c_[np.ones(box.sum()), s[box], x[box]]
    b = huber_fit(X, rm[box]); r = rm[box] - X @ b
    return float(spearmanr(r, t)[0])


def nulls(v, rm, Tm, rng, n, sub=None, want_rho=False):
    ks, rhos, ns = [], [], []
    for dl in rng.uniform(*CFG['dl'], n):
        k, nb, aux = k_of(v, rm, frame(dl), Tm, sub)
        if np.isfinite(k):
            ks.append(k); ns.append(nb)
            if want_rho:
                rhos.append(spearman_resid(rm, aux))
    return np.array(ks), np.array(rhos), np.array(ns)


def claim_k(Tm):
    """k_claim = -7 / (median T on Entry 192's strip - median T in its off bands), from the template alone."""
    g = np.linspace(0.05, 1, 400)
    sL = Tm.F0[4]
    S, X = np.meshgrid(np.linspace(0.2, sL - 0.2, 300), np.linspace(-8, 8, 161))
    v = sky_of(S.ravel(), X.ravel(), Tm.F0)
    box, s, x = place(v, Tm.F0)
    t = Tm.T(S.ravel(), X.ravel())
    on = box & (np.abs(x) <= CFG['x_on']); off = box & (np.abs(x) >= CFG['x_off'][0]) & (np.abs(x) <= CFG['x_off'][1])
    dT = float(np.median(t[on]) - np.median(t[off]))
    return CFG['claim'] / dT, dict(T_on_median=float(np.median(t[on])), T_off_median=float(np.median(t[off])), dT=dT,
                                   T_box_quantiles=[float(q) for q in np.quantile(t[box], [0.05, 0.25, 0.5, 0.75, 0.95])])


def decide(R):
    if R['n_box'] < CFG['min_box']:
        return 'not tested'
    ex, sd, kc = R['k'] - R['null_mean'], R['null_sd'], R['k_claim']
    t = ex / sd
    if t <= -3:
        return 'follows the Bridge’s gas, claimed sign' + (', claimed size' if abs(ex - kc) <= 2 * sd else '')
    if t >= 3:
        return 'follows the Bridge’s gas, opposite sign'
    if abs(t) < 2 and ex - 3 * sd > kc:
        return 'does not follow the Bridge’s gas; claimed coefficient excluded'
    return 'unresolved'


def sources():
    src = bc.sources()
    keep = np.abs(src['b']) >= CFG['bmin']
    return unit(src['l'][keep] % 360.0, src['b'][keep]), src['rm'][keep], src['l'][keep] % 360.0, src['b'][keep]


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    Tm = Template()
    kc, tr = claim_k(Tm)
    out = dict(config=CFG, map=dict(nside=Tm.nside, nest=Tm.nest, coordsys=Tm.coord), k_claim=kc, template=tr)
    print(json.dumps({k: v for k, v in out.items() if k != 'config'}, default=float), flush=True)
    if mode == 'tracer':
        json.dump(out, open(os.path.join(HERE, 'tracer.json'), 'w'), indent=1, default=float); return
    v, rm, l, b = sources()
    if mode == 'synthetic':
        import healpy as hp
        ell = np.arange(3 * 64).astype(float); cl = np.zeros_like(ell); cl[2:] = ell[2:] ** -2.5
        res = {}
        for inj in (0.0, 1.0):
            rows = []
            for k in range(CFG['nsyn']):
                m = hp.synfast(cl, 64); m = m / m.std() * 15.0
                pix = hp.ang2pix(64, l, b, lonlat=True)
                r = 10 * np.cos(np.radians(l - 80)) * np.cos(np.radians(b)) / np.abs(np.sin(np.radians(b))) + m[pix] + 7.5 * rng.standard_normal(len(l))
                box, s, x = place(v, Tm.F0)
                r[box] += inj * kc * Tm.T(s[box], x[box])
                kk, nb, _ = k_of(v, r, Tm.F0, Tm)
                ks, _, _ = nulls(v, r, Tm, rng, CFG['nnull_syn'])
                R = dict(k=kk, n_box=nb, null_mean=float(ks.mean()), null_sd=float(ks.std(ddof=1)), k_claim=kc)
                R['t'] = (kk - R['null_mean']) / R['null_sd']; R['decision'] = decide(R); rows.append(R)
                print(inj, {q: (round(w, 3) if isinstance(w, float) else w) for q, w in R.items()}, flush=True)
            res['inject_%g' % inj] = rows
        out['synthetic'] = res
        json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1, default=float)
    else:
        k, nb, aux = k_of(v, rm, Tm.F0, Tm)
        ks, rhos, ns = nulls(v, rm, Tm, rng, CFG['nnull'], want_rho=True)
        R = dict(k=k, n_box=nb, null_mean=float(ks.mean()), null_sd=float(ks.std(ddof=1)), null_n=int(len(ks)), null_box_median=float(np.median(ns)),
                 k_claim=kc)
        R['t'] = (k - R['null_mean']) / R['null_sd']; R['excess'] = k - R['null_mean']
        out['primary'] = R; out['decision'] = decide(R)
        rep = {}
        rho = spearman_resid(rm, aux)
        rep['spearman'] = dict(rho=rho, null_mean=float(rhos.mean()), null_sd=float(rhos.std(ddof=1)), t=float((rho - rhos.mean()) / rhos.std(ddof=1)))
        box, s, x, t, beta = aux
        Nown = Tm.at_sky(v[box])
        X = np.c_[np.ones(box.sum()), s[box], x[box], Nown]
        rep['k_own_position_real_frame'] = float(huber_fit(X, rm[box])[3])
        rep['plane_and_k'] = [float(q) for q in beta]
        for name, f in (('smc_half', lambda s_, sL: s_ < sL / 2), ('lmc_half', lambda s_, sL: s_ >= sL / 2)):
            kh, nh, _ = k_of(v, rm, Tm.F0, Tm, sub=f)
            kn, _, _ = nulls(v, rm, Tm, np.random.default_rng(CFG['seed'] + 1), 100, sub=f)
            rep[name] = dict(k=kh, n=nh, null_mean=float(np.nanmean(kn)), null_sd=float(np.nanstd(kn, ddof=1)), t=float((kh - np.nanmean(kn)) / np.nanstd(kn, ddof=1)))
        out['reported'] = rep
        out['null_k'] = [round(float(q), 3) for q in ks]
        json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    out['seconds'] = round(time.time() - t0)
    print('seconds', out['seconds'], 'decision', out.get('decision'))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'tracer')
