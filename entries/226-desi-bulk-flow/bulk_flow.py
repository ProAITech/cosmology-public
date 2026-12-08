# -*- coding: utf-8 -*-
"""Workbench Entry 226: the bulk flow in DESI DR1's peculiar velocities, against the standard model and against Cosmicflows-4.

The claim.  With Cosmicflows-4, Watkins et al. (2023, MNRAS 524, 1885; arXiv:2302.02028, their table of results) find the bulk
flow of an ideal survey with Gaussian depth R: 387 +- 28 km/s toward (l, b) = (297, -6) deg at R = 150 Mpc/h and 419 +- 36 toward
(298, -8) at R = 200, where the standard model expects an rms of 139 and 120 km/s (probabilities 0.023% and 0.00021%).  Other
analyses of the same catalogue find less tension (Entry 126).  DESI DR1's peculiar velocities (Fundamental Plane and Tully-Fisher;
80,628 galaxies at 0.01 < z < 0.1, Dec -19 to +79) are an independent sample with independent distance indicators.
This test.  (1) Is DESI's own bulk flow unusual for the standard model?  (2) Is it consistent with the Cosmicflows-4 flow, allowing
for the difference between DESI's window and the ideal survey?  Both against Gaussian linear velocity fields sampled at the real
positions with the real errors.  Primary statistic: u_par, the component of the flow fitted to all galaxies along the Cosmicflows-4
direction at R = 200 Mpc/h, (298, -8).  A: z = (u_par - mean)/sd over the standard-model skies; z >= 3 beyond (along), z <= -3
beyond (opposite), |z| < 2 consistent, else unresolved.  B: z = (u_par - 419 - mean(D))/sqrt(var(D) + 36^2), D the simulated
difference between u_par and the ideal survey's (Gaussian R, Gaussian R/sqrt2, top hat R; R = 200), the window with the smallest
|z| deciding; |z| >= 3 Cosmicflows-4's flow excluded in DESI's volume, |z| < 2 consistent, else unresolved.  Three-component
chi^2 at every radius, and the comparison at R = 150, are reported only.  Safeguard: a flow of all galaxies within 20 deg of the
CMB apex and within 100 km/s of 370 km/s means the redshifts may be heliocentric: not tested.
Data.  data/desi-dr1-pv/Figure_data_points_and_codes.zip (Zenodo 10.5281/zenodo.17602818, the figure data of "The DESI DR1 Peculiar
  Velocity Survey: growth rate measurements from the maximum likelihood fields method", CC-BY-4.0; 227,906,536 bytes, md5
  7c144462c9a6ea3dc9d04829d0536396, sha256 3fc1d85360f57745ccff184160f05eb9275158f1b7d8892ca490e54278674774, fetched 7 December
  2026); member Figure_data_points_and_codes/Figure9/data_all_combined.npy (80,628 x 5 float32, columns as the authors' plot script
  reads them: log-distance ratio eta, RA (rad), Dec (rad), redshift, error of eta).  The redshift is taken to be the CMB-frame
  redshift the papers use to define eta (a safeguard in the rule checks this).
Model.  eta_n = (rhat_n . U) / kappa_n + eta0, kappa_n = c ln10 / ((1+z) c / (H(z) d(z)) - 1) (Carreres et al. 2023, as in the
  DESI FP paper's eq. 17), weights 1 / (eps_n^2 + (sigma*/kappa_n)^2), sigma* = 300 km/s; U in Galactic Cartesian; eta0 a free
  zero point.  Least squares in spheres r < R (comoving, flat LCDM Om = 0.31377, distances in Mpc/h).
Null.  Gaussian random fields in two 256^3 boxes (8000 Mpc/h for k < 0.02 h/Mpc, 2000 Mpc/h above), Eisenstein-Hu (no wiggle) linear spectrum, Planck 2018
  (Om 0.31377, Ob 0.0493, h 0.674, ns 0.965, sigma8 0.811), v(k) = i f 100 delta(k) k/k^2 km/s, f = Om^0.55; observer at the centre;
  v sampled by trilinear interpolation at each galaxy, plus a Gaussian 300 km/s, converted to eta and given the galaxy's error.  The
  ideal survey: 40,000 fixed points, isotropic, radial density proportional to exp(-r^2 / 2R^2); U_ideal = (3/N) sum rhat (rhat . v).
Run:  .venv/bin/python -I entries/226-desi-bulk-flow/bulk_flow.py sample | validate | sims N | synthetic | run
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
NPY = os.path.join(ROOT, 'data', 'desi-dr1-pv', 'Figure_data_points_and_codes', 'Figure9', 'data_all_combined.npy')
C = 299792.458
COS = dict(Om=0.31377, Ob=0.0493, h=0.674, ns=0.965, s8=0.811)
CFG = dict(sigstar=300.0, L=2000.0, N=256, n_ideal=40000, radii=[100.0, 150.0, 200.0, 1e9], seed=20261226,
           cf4={150.0: dict(amp=387.0, err=28.0, l=297.0, b=-6.0, exp=139.0), 200.0: dict(amp=419.0, err=36.0, l=298.0, b=-8.0, exp=120.0)},
           cmb=dict(amp=369.8, l=264.02, b=48.25))
MG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])


def unit_lb(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])


def dist_table():
    z = np.linspace(0, 0.3, 6001); E = np.sqrt(COS['Om'] * (1 + z) ** 3 + 1 - COS['Om'])
    d = (C / 100.0) * np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(z))])
    return z, d, E


def galaxies(read_eta=False):
    A = np.load(NPY)
    ra, dec, z, eps = A[:, 1].astype(float), A[:, 2].astype(float), A[:, 3].astype(float), A[:, 4].astype(float)
    zt, dt, Et = dist_table(); d = np.interp(z, zt, dt); E = np.interp(z, zt, Et)
    kappa = C * np.log(10) / ((1 + z) * C / (100.0 * E * d) - 1)
    v = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    g = (MG @ v).T                                            # Galactic unit vectors
    G = dict(r=d, rhat=g, kappa=kappa, eps=eps, z=z)
    if read_eta:
        G['eta'] = A[:, 0].astype(float)
    return G


def fit(G, eta, R):
    m = G['r'] < R
    X = np.column_stack([G['rhat'][m] / G['kappa'][m, None], np.ones(m.sum())])
    w = 1.0 / (G['eps'][m] ** 2 + (CFG['sigstar'] / G['kappa'][m]) ** 2)
    A = (X * w[:, None]).T @ X; bvec = (X * w[:, None]).T @ eta[m]
    cov = np.linalg.inv(A); p = cov @ bvec
    return p[:3], cov[:3, :3], p[3], int(m.sum())


def power_spectrum(k):
    Om, Ob, h, ns = COS['Om'], COS['Ob'], COS['h'], COS['ns']
    om = Om * h * h; fb = Ob / Om
    s = 44.5 * np.log(9.83 / om) / np.sqrt(1 + 10 * (Ob * h * h) ** 0.75)
    aG = 1 - 0.328 * np.log(431 * om) * fb + 0.38 * np.log(22.3 * om) * fb ** 2
    kk = k * h
    Geff = Om * h * (aG + (1 - aG) / (1 + (0.43 * kk * s) ** 4))
    q = k / Geff * (2.7255 / 2.7) ** 2
    L0 = np.log(2 * np.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    T = L0 / (L0 + C0 * q * q)
    return k ** ns * T ** 2


def normalise():
    k = np.logspace(-4, 2, 20000); P = power_spectrum(k)
    x = 8.0 * k; W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
    s2 = np.trapezoid(k ** 2 * P * W ** 2, k) / (2 * np.pi ** 2)
    return COS['s8'] ** 2 / s2


def ideal_points(R, n, rng, kind='gauss'):
    """isotropic points: 'gauss' radial density ~ exp(-r^2/2R^2) (r^2 exp(-r^2/2R^2) dr is chi with 3 dof scaled by R);
    'tophat' uniform inside R"""
    u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    r = R * np.sqrt(rng.chisquare(3, n)) if kind == 'gauss' else R * rng.random(n) ** (1 / 3)
    return r, u


WINDOWS = {'g': ('gauss', 1.0), 'g2': ('gauss', 1 / np.sqrt(2)), 't': ('tophat', 1.0)}


def ideal_set():
    rI = np.random.default_rng(7)
    return {f'{w}_{int(R)}': ideal_points(R * fac, CFG['n_ideal'], rI, kind) for R in (150.0, 200.0) for w, (kind, fac) in WINDOWS.items()}


class Grid:
    """one periodic box, observer at the centre, holding only the modes with kmin <= k < kmax"""
    def __init__(self, L, N, kmin, kmax):
        self.L, self.N, self.dx = L, N, L / N
        k1 = 2 * np.pi * np.fft.fftfreq(N, d=L / N); kz = 2 * np.pi * np.fft.rfftfreq(N, d=L / N)
        self.kx, self.ky, self.kz = np.meshgrid(k1, k1, kz, indexing='ij')
        k2 = self.kx ** 2 + self.ky ** 2 + self.kz ** 2; k2[0, 0, 0] = 1.0
        k = np.sqrt(k2)
        A = normalise(); P = A * power_spectrum(k); P[0, 0, 0] = 0.0
        P[(k < kmin) | (k >= kmax)] = 0.0
        self.amp = np.sqrt(P / L ** 3) * N ** 3          # irfftn of amp * (unit complex Gaussian) has the right variance
        self.k2 = k2
        self.f = COS['Om'] ** 0.55

    def velocity(self, rng):
        N = self.N
        dk = (rng.normal(size=self.k2.shape) + 1j * rng.normal(size=self.k2.shape)) / np.sqrt(2) * self.amp
        return [np.fft.irfftn(1j * self.f * 100.0 * dk * kc / self.k2, s=(N, N, N)) for kc in (self.kx, self.ky, self.kz)]

    def sample(self, comps, pos):
        """trilinear interpolation of each component at positions (n, 3) in Mpc/h"""
        g = (pos + self.L / 2) / self.dx - 0.5
        i0 = np.floor(g).astype(int); t = g - i0; N = self.N
        res = np.zeros((len(pos), 3))
        for dxi in (0, 1):
            for dyi in (0, 1):
                for dzi in (0, 1):
                    w = (t[:, 0] if dxi else 1 - t[:, 0]) * (t[:, 1] if dyi else 1 - t[:, 1]) * (t[:, 2] if dzi else 1 - t[:, 2])
                    ii = (i0[:, 0] + dxi) % N; jj = (i0[:, 1] + dyi) % N; kk = (i0[:, 2] + dzi) % N
                    for c in range(3):
                        res[:, c] += w * comps[c][ii, jj, kk]
        return res


class Field:
    """two boxes: 8000 Mpc/h for k < 0.02 h/Mpc, 2000 Mpc/h for k >= 0.02 (the large box restores the modes a 2000 Mpc/h box
    lacks, which carry a quarter to a third of the bulk-flow rms at R = 150-200 Mpc/h)"""
    KSPLIT = 0.02

    def __init__(self):
        self.big = Grid(8000.0, 256, 0.0, self.KSPLIT)
        self.small = Grid(CFG['L'], CFG['N'], self.KSPLIT, 1e9)
        self.f = self.small.f

    def velocity(self, rng):
        return (self.big.velocity(rng), self.small.velocity(rng))

    def sample(self, comps, pos):
        return self.big.sample(comps[0], pos) + self.small.sample(comps[1], pos)


def one_sim(F, G, ideal, rng, add=None):
    comps = F.velocity(rng)
    pos = G['rhat'] * G['r'][:, None]
    vg = F.sample(comps, pos)
    if add is not None:
        vg = vg + add[None, :]
    vr = (vg * G['rhat']).sum(1) + rng.normal(0, CFG['sigstar'], len(vg))
    eta = vr / G['kappa'] + rng.normal(0, 1, len(vr)) * G['eps']
    out = {}
    for R in CFG['radii']:
        U, _, _, _ = fit(G, eta, R); out['desi_%g' % R] = U
    for R, (rI, uI) in ideal.items():
        vI = F.sample(comps, uI * rI[:, None])
        if add is not None:
            vI = vI + add[None, :]
        out['ideal_%s' % R] = 3.0 * (uI * (vI * uI).sum(1)[:, None]).mean(0)
    out['rms1d'] = float(np.sqrt(np.mean([a.var() + b.var() for a, b in zip(comps[0], comps[1])])))
    return out


def sims(nsim, tag='lcdm', add=None, seed=None):
    rng = np.random.default_rng(CFG['seed'] if seed is None else seed)
    G = galaxies(); F = Field()
    ideal = ideal_set()
    res = []
    t0 = time.time()
    for s in range(nsim):
        res.append(one_sim(F, G, ideal, rng, add))
        if s % 20 == 0:
            print(tag, s, round(time.time() - t0), flush=True)
    keys = res[0].keys()
    arr = {k: np.array([r[k] for r in res]) for k in keys}
    np.savez(os.path.join(HERE, f'sims_{tag}.npz'), **arr)
    return arr


def sample():
    G = galaxies()
    out = dict(n=int(len(G['r'])), within={str(int(R)) if R < 1e8 else 'all': int((G['r'] < R).sum()) for R in CFG['radii']},
               r_max=float(G['r'].max()), eps_median=float(np.median(G['eps'])), kappa_median=float(np.median(G['kappa'])))
    for R in CFG['radii']:
        m = G['r'] < R
        X = np.column_stack([G['rhat'][m] / G['kappa'][m, None], np.ones(m.sum())])
        w = 1.0 / (G['eps'][m] ** 2 + (CFG['sigstar'] / G['kappa'][m]) ** 2)
        cov = np.linalg.inv((X * w[:, None]).T @ X)[:3, :3]
        out['noise_sd_%s' % ('all' if R > 1e8 else int(R))] = [float(x) for x in np.sqrt(np.linalg.eigvalsh(cov))]
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


# ---------------------------------------------------------------------------------------------------------------- the decision


def cf4_vec(R):
    c = CFG['cf4'][R]
    return c['amp'] * unit_lb(c['l'], c['b'])


def lb_of(U):
    u = U / np.linalg.norm(U)
    return float(np.degrees(np.arctan2(u[1], u[0])) % 360), float(np.degrees(np.arcsin(u[2])))


def chi2_p(d, Cm):
    from scipy.stats import chi2
    x = float(d @ np.linalg.solve(Cm, d))
    return x, float(chi2.sf(x, 3))


def decide(obs, L):
    """obs: {'desi_R': U}; L: arrays from the standard-model simulations"""
    out = {}
    Ua = obs['desi_1e+09']; cmb = CFG['cmb']
    ang = float(np.degrees(np.arccos(np.clip(Ua @ unit_lb(cmb['l'], cmb['b']) / np.linalg.norm(Ua), -1, 1))))
    out['frame_check'] = dict(angle_to_cmb_apex=ang, amplitude=float(np.linalg.norm(Ua)))
    if ang < 20 and abs(np.linalg.norm(Ua) - cmb['amp']) < 100:
        out['decision'] = 'not tested: the flow matches the Sun\'s motion against the CMB, so the redshifts may not be in the CMB frame'
        return out
    for R in (200.0, 150.0, 100.0, 1e9):
        key = 'desi_%g' % R; U = obs[key]; S = L[key]
        m = S.mean(0); Cm = np.cov(S.T)
        x, p = chi2_p(U - m, Cm)
        xs = np.array([float((u - m) @ np.linalg.solve(Cm, u - m)) for u in S])
        l, b = lb_of(U)
        rec = dict(U=[float(v) for v in U], amp=float(np.linalg.norm(U)), l=l, b=b, sd_axes=[float(v) for v in np.sqrt(np.diag(Cm))],
                   sim_rms=float(np.sqrt((S ** 2).sum(1).mean())), chi2_lcdm=x, p_lcdm=p, p_lcdm_empirical=float((xs >= x).mean()))
        if R in CFG['cf4']:
            d = U - cf4_vec(R); axis = unit_lb(CFG['cf4'][R]['l'], CFG['cf4'][R]['b'])
            rec['along_cf4_axis'] = float(U @ axis)
            rec['cf4'] = {}
            for w in WINDOWS:
                D = S - L['ideal_%s_%d' % (w, int(R))]
                Cd = np.cov(D.T) + CFG['cf4'][R]['err'] ** 2 * np.eye(3)
                xw, pw = chi2_p(d - D.mean(0), Cd)
                rec['cf4'][w] = dict(chi2=xw, p=pw, sd_along_axis=float(np.sqrt(axis @ Cd @ axis)))
            rec['cf4_p_conservative'] = max(v['p'] for v in rec['cf4'].values())
        out['R_%g' % R] = rec
    # primary statistics (fixed on simulations before the data were fitted): the component of the flow of all galaxies along the
    # Cosmicflows-4 direction at R = 200, u_par
    ax = unit_lb(CFG['cf4'][200.0]['l'], CFG['cf4'][200.0]['b']); amp, err = CFG['cf4'][200.0]['amp'], CFG['cf4'][200.0]['err']
    S = L['desi_1e+09'] @ ax; upar = float(obs['desi_1e+09'] @ ax)
    zl = (upar - S.mean()) / S.std(ddof=1)
    zw = {}
    for w in WINDOWS:
        D = (L['desi_1e+09'] - L['ideal_%s_200' % w]) @ ax
        zw[w] = float((upar - amp - D.mean()) / np.sqrt(D.var(ddof=1) + err ** 2))
    wsel = min(zw, key=lambda k: abs(zw[k]))
    out['primary'] = dict(u_par=upar, lcdm_mean=float(S.mean()), lcdm_sd=float(S.std(ddof=1)), z_lcdm=float(zl), z_cf4=zw, z_cf4_decisive=zw[wsel],
                          window_decisive=wsel)
    t1 = ('a flow beyond the standard model along the Cosmicflows-4 direction' if zl >= 3 else
          'a flow beyond the standard model, opposite to Cosmicflows-4' if zl <= -3 else
          'consistent with the standard model' if abs(zl) < 2 else 'unresolved against the standard model')
    zc = zw[wsel]
    t2 = 'Cosmicflows-4\'s flow excluded in DESI\'s volume' if abs(zc) >= 3 else ('consistent with Cosmicflows-4\'s flow' if abs(zc) < 2 else 'unresolved against Cosmicflows-4')
    out['decision'] = dict(standard_model=t1, cosmicflows4=t2)
    return out


def load_sims(tag):
    z = np.load(os.path.join(HERE, f'sims_{tag}.npz'))
    return {k: z[k] for k in z.files}


def synthetic():
    L = load_sims('lcdm'); res = {}
    for tag in ('lcdm', 'cf4'):
        S = load_sims(tag); n = len(S['desi_200'])
        tally = {'standard_model': {}, 'cosmicflows4': {}}
        amps = []; frame = 0
        for i in range(n):
            obs = {k: S[k][i] for k in S if k.startswith('desi_')}
            dcs = decide(obs, L)['decision']
            if isinstance(dcs, str):
                frame += 1; continue
            for k in tally:
                tally[k][dcs[k]] = tally[k].get(dcs[k], 0) + 1
            amps.append(float(np.linalg.norm(obs['desi_200'])))
        res[tag] = dict(n=n, outcomes=tally, frame_safeguard_fired=frame, amp200_median=float(np.median(amps)), amp200_10_90=[float(q) for q in np.quantile(amps, [0.1, 0.9])])
        print(tag, json.dumps(res[tag]), flush=True)
    i0 = {w: float(np.sqrt((L['ideal_%s_200' % w] ** 2).sum(1).mean())) for w in WINDOWS}
    res['ideal_rms_200'] = i0; res['ideal_rms_150'] = {w: float(np.sqrt((L['ideal_%s_150' % w] ** 2).sum(1).mean())) for w in WINDOWS}
    res['field_rms_per_axis'] = float(L['rms1d'].mean())
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    G = galaxies(read_eta=True); L = load_sims('lcdm')
    obs = {}; fits = {}
    for R in CFG['radii']:
        U, Cn, e0, n = fit(G, G['eta'], R); obs['desi_%g' % R] = U
        fits['%g' % R] = dict(n=n, U=[float(v) for v in U], noise_sd=[float(v) for v in np.sqrt(np.diag(Cn))], eta0=float(e0))
    out = dict(config={k: v for k, v in CFG.items() if k != 'cf4'}, cf4=CFG['cf4'], fits=fits, result=decide(obs, L))
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    print(json.dumps(out['result'], indent=1, default=float))


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'sample':
        sample()
    elif mode == 'synthetic':
        synthetic()
    elif mode == 'run':
        run()
    elif mode == 'sims':
        tag = sys.argv[3] if len(sys.argv) > 3 else 'lcdm'
        add = None
        if tag == 'cf4':      # a coherent flow of Cosmicflows-4's size and direction added to every point
            add = 403.0 * unit_lb(297.5, -7.0)
        sims(int(sys.argv[2]), tag=tag, add=add, seed=CFG['seed'] + (1 if tag == 'cf4' else 0))
