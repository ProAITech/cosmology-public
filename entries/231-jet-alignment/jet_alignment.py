# -*- coding: utf-8 -*-
"""Workbench Entry 231: are radio galaxies aligned across the sky, or is the reported alignment made by the telescopes?

Claims: the position angles (PAs) of radio galaxies are aligned over ~0.5-4 deg, reported in a GMRT deep field (Taylor &
Jagannathan 2016, > 0.5 deg), in FIRST (Contigiani et al. 2017, marginal, < 2.5 deg) and in LoTSS DR1 (Osinga et al. 2020, 2D,
~4 deg, carried by the brightest sources, none in 3D); not seen in a deeper LOFAR field (Simonte et al. 2023), with VLBI jets
(Mandarakas et al. 2021) or in SUMSS (Blinov et al. 2026).  Plasma-universe readings would need ordered fields or
currents over tens of Mpc.  Every claim uses one telescope, where the beam, its variation across mosaics and the source finder
can align PAs too.  A real alignment on the sky is the same for two telescopes; an instrumental one is not.

Test: the PA correlation between LoTSS DR2 sources (LOFAR, 144 MHz, 6") and different FIRST sources (VLA, 1.4 GHz, 5"),
0.75-4 deg apart, against FIRST PAs shuffled within 54 deg^2 cells.  The rule is frozen in the Workbench (section 231) before any
position angle is read; positions, sizes and axis ratios are read first, to select resolved, elongated sources.

Statistic: with M(p) = sum over the sources in HEALPix pixel p (nside 128) of exp(2i PA), and for each pixel pair (p, q) the
bearings b_pq (at p, toward q) and b_qp (at q, toward p),
    xi+ = sum Re[ M_L(p) conj(M_F(q)) exp(-2i (b_pq - b_qp)) ] / sum N_L(p) N_F(q)
over pixel pairs 0.75-4 deg apart: the mean cos 2(phi_i - phi_k) of the two PAs, each measured from the great circle joining them
(the parallel-transport form of Jain et al. 2004).  It is +1 for PAs that agree, 0 for random ones.

Data (git-ignored):
  data/lotss-dr2/LoTSS_DR2_v110_masked.srl.fits   LoTSS DR2 source catalogue v1.1, masked (Shimwell et al. 2022, A&A 659, A1),
      https://lofar-surveys.org/public/DR2/catalogues/LoTSS_DR2_v110_masked.srl.fits; size and sha256 in sample.json.
  data/first-14dec17/first14.tsv   FIRST catalogue, 14Dec17 version (Helfand, White & Becker 2015, ApJ 801, 26), VizieR
      VIII/92/first14 through vizier.cfa.harvard.edu (asu-tsv, decimal coordinates); size and sha256 in sample.json.
Run from the repository root:
  .venv/bin/python -I entries/231-jet-alignment/jet_alignment.py sample | synthetic | run
"""
import hashlib, json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
LOTSS = os.path.join(ROOT, 'data', 'lotss-dr2', 'LoTSS_DR2_v110_masked.srl.fits')
FIRST = os.path.join(ROOT, 'data', 'first-14dec17', 'first14.tsv')
CFG = dict(nside=128, cell_nside=8, rmin=0.75, rmax=4.0, bins=[[0.75, 1.5], [1.5, 4.0]], nshuf=1000, seed=20261231,
           lotss=dict(dc_maj_min=10.0, axis_ratio_max=0.5, e_pa_max=10.0),
           first=dict(maj_min=4.0, axis_ratio_max=0.5, ps_max=0.05, fpeak_min=2.0))
D2R = np.pi / 180


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ catalogues
def load_lotss(read_pa):
    from astropy.io import fits
    with fits.open(LOTSS, memmap=True) as h:
        d = h[1].data
        ra, dec = np.asarray(d['RA'], float), np.asarray(d['DEC'], float)
        dmaj, dmin, epa = np.asarray(d['DC_Maj'], float), np.asarray(d['DC_Min'], float), np.asarray(d['E_DC_PA'], float)
        pa = np.asarray(d['DC_PA'], float) if read_pa else None
    c = CFG['lotss']
    ok = np.isfinite(ra) & np.isfinite(dec) & (dmaj >= c['dc_maj_min']) & (dmin <= c['axis_ratio_max'] * dmaj) & np.isfinite(epa) & (epa <= c['e_pa_max'])
    out = dict(ra=ra[ok], dec=dec[ok], maj=dmaj[ok], n_rows=int(len(ra)))
    if read_pa:
        out['pa'] = pa[ok]
    return out


def load_first(read_pa):
    lines = [l.rstrip('\n') for l in open(FIRST, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [x.strip() for x in lines[0].split('\t')]
    rows = [l.split('\t') for l in lines[3:]]
    col = lambda k: np.array([float(r[H.index(k)]) if r[H.index(k)].strip() else np.nan for r in rows])

    def sexa(k, hours):
        out = np.empty(len(rows))
        for n, r in enumerate(rows):
            f = r[H.index(k)].split()
            v = abs(float(f[0])) + float(f[1]) / 60 + float(f[2]) / 3600
            out[n] = (15 * v if hours else v) * (-1 if f[0].strip().startswith('-') else 1)
        return out
    ra, dec, ps, fp, mj, mn = sexa('RAJ2000', True), sexa('DEJ2000', False), col('p(S)'), col('Fpeak'), col('Maj'), col('Min')
    c = CFG['first']
    ok = np.isfinite(ra) & np.isfinite(dec) & (ps < c['ps_max']) & (fp >= c['fpeak_min']) & (mj >= c['maj_min']) & (mn <= c['axis_ratio_max'] * mj)
    out = dict(ra=ra[ok], dec=dec[ok], maj=mj[ok], n_rows=int(len(ra)))
    if read_pa:
        out['pa'] = col('PA')[ok]
    return out


# ------------------------------------------------------------------------------------------------ pixel pairs
def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def bearing(v1, v2):
    """position angle (east of north, radians) at v1 of the great circle toward v2"""
    north = np.array([0.0, 0.0, 1.0])
    n = north - (v1 @ north)[:, None] * v1; n /= np.linalg.norm(n, axis=1)[:, None]
    e = np.cross(n, v1)                           # east at v1 (n x r points east for r outward... checked in sample())
    t = v2 - (np.sum(v1 * v2, 1))[:, None] * v1
    return np.arctan2(np.sum(t * e, 1), np.sum(t * n, 1))


def pixel_pairs(pix_a, pix_b, rmin, rmax, nside):
    """pixel pairs (a in pix_a, b in pix_b) with centres rmin-rmax deg apart, and the transport phases"""
    import healpy as hp
    va = np.array(hp.pix2vec(nside, pix_a)).T; vb = np.array(hp.pix2vec(nside, pix_b)).T
    tb = cKDTree(vb); L = tb.query_ball_point(va, 2 * np.sin(np.radians(rmax) / 2))
    ia = np.repeat(np.arange(len(pix_a)), [len(x) for x in L]); ib = np.concatenate([np.asarray(x, int) for x in L]) if len(ia) else np.array([], int)
    sep = np.degrees(2 * np.arcsin(np.clip(np.linalg.norm(va[ia] - vb[ib], axis=1) / 2, 0, 1)))
    k = sep >= rmin; ia, ib, sep = ia[k], ib[k], sep[k]
    bab = bearing(va[ia], vb[ib]); bba = bearing(vb[ib], va[ia])
    return dict(ia=ia, ib=ib, sep=sep, plus=(bab - bba), minus=(bab + bba))


def maps(cat, pa, nside):
    import healpy as hp
    pix = hp.ang2pix(nside, cat['ra'], cat['dec'], lonlat=True)
    u, inv = np.unique(pix, return_inverse=True)
    z = np.exp(2j * np.radians(pa)) if pa is not None else None
    N = np.bincount(inv).astype(float)
    M = (np.bincount(inv, z.real) + 1j * np.bincount(inv, z.imag)) if z is not None else None
    return u, inv, N, M


def prepare_pairs(P, Na, Nb):
    """per selection: pixel indices, transport phases and the normaliser, so each statistic is one gather and one sum"""
    sels = dict(primary=(P['sep'] >= CFG['rmin']) & (P['sep'] < CFG['rmax']))
    for j, (a, b) in enumerate(CFG['bins']):
        sels['bin%d' % j] = (P['sep'] >= a) & (P['sep'] < b)
    out = {}
    for k, m in sels.items():
        ia, ib = P['ia'][m], P['ib'][m]
        out[k] = dict(ia=ia, ib=ib, ph=np.exp(-2j * P['plus'][m]).astype(np.complex64), norm=float((Na[ia] * Nb[ib]).sum()))
        if k == 'primary':
            out[k]['phm'] = np.exp(-2j * P['minus'][m]).astype(np.complex64)
    return out


def xi(Ma, Mb, Q, minus=False):
    if minus:
        return float(np.real(Ma[Q['ia']] * Mb[Q['ib']] * Q['phm']).sum() / Q['norm'])
    return float(np.real(Ma[Q['ia']] * np.conj(Mb[Q['ib']]) * Q['ph']).sum() / Q['norm'])


def cells_of(cat):
    import healpy as hp
    return hp.ang2pix(CFG['cell_nside'], cat['ra'], cat['dec'], lonlat=True)


def shuffle_within(pa, cells, g):
    out = pa.copy()
    order = np.argsort(cells, kind='stable'); cs = cells[order]
    starts = np.r_[0, np.nonzero(np.diff(cs))[0] + 1, len(cs)]
    for a, b in zip(starts[:-1], starts[1:]):
        idx = order[a:b]; out[idx] = pa[idx][g.permutation(b - a)]
    return out


def setup(L, F):
    nside = CFG['nside']
    uL, iL, NL, _ = maps(L, None, nside); uF, iF, NF, _ = maps(F, None, nside)
    lo, hi = CFG['rmin'], max(b[1] for b in CFG['bins'])
    P = dict(LF=pixel_pairs(uL, uF, lo, hi, nside), LL=pixel_pairs(uL, uL, lo, hi, nside), FF=pixel_pairs(uF, uF, lo, hi, nside))
    Q = dict(LF=prepare_pairs(P['LF'], NL, NF), LL=prepare_pairs(P['LL'], NL, NL), FF=prepare_pairs(P['FF'], NF, NF))
    return dict(uL=uL, iL=iL, NL=NL, uF=uF, iF=iF, NF=NF, P=P, Q=Q)


def Mof(inv, n, pa):
    z = np.exp(2j * np.radians(pa))
    return (np.bincount(inv, z.real, minlength=n) + 1j * np.bincount(inv, z.imag, minlength=n)).astype(np.complex64)


def statistics(S, paL, paF, keys=('LF', 'LL', 'FF')):
    ML = Mof(S['iL'], len(S['uL']), paL) if paL is not None else None
    MF = Mof(S['iF'], len(S['uF']), paF) if paF is not None else None
    pick = dict(LF=(ML, MF), LL=(ML, ML), FF=(MF, MF))
    out = {}
    for key in keys:
        Ma, Mb = pick[key]; Q = S['Q'][key]
        out[key] = dict(primary=xi(Ma, Mb, Q['primary']), primary_minus=xi(Ma, Mb, Q['primary'], minus=True),
                        bins=[xi(Ma, Mb, Q['bin%d' % j]) for j in range(len(CFG['bins']))])
    return out


def null_test(S, L, F, paL, paF, nshuf, seed):
    """real statistics and their nulls: FIRST shuffled within cells for LF and FF, LoTSS shuffled within cells for LL"""
    g = np.random.default_rng(seed); cL, cF = cells_of(L), cells_of(F)
    real = statistics(S, paL, paF); acc = {k: [] for k in ('LF', 'LL', 'FF')}
    t0 = time.time()
    for s in range(nshuf):
        pF = shuffle_within(paF, cF, g); pL = shuffle_within(paL, cL, g)
        a = statistics(S, paL, pF, ('LF', 'FF')); b = statistics(S, pL, None, ('LL',))
        acc['LF'].append(a['LF']); acc['FF'].append(a['FF']); acc['LL'].append(b['LL'])
        if s % 100 == 0:
            print('shuffle', s, round(time.time() - t0), flush=True)
    res = {}
    for k in acc:
        res[k] = {}
        for name in ('primary', 'primary_minus'):
            v = np.array([a[name] for a in acc[k]])
            res[k][name] = dict(value=real[k][name], null_mean=float(v.mean()), null_sd=float(v.std(ddof=1)), t=float((real[k][name] - v.mean()) / v.std(ddof=1)))
        vb = np.array([a['bins'] for a in acc[k]])
        res[k]['bins'] = [dict(lo=a, hi=b, value=real[k]['bins'][j], null_mean=float(vb[:, j].mean()), null_sd=float(vb[:, j].std(ddof=1)),
                               t=float((real[k]['bins'][j] - vb[:, j].mean()) / vb[:, j].std(ddof=1))) for j, (a, b) in enumerate(CFG['bins'])]
    return res


def decide(R):
    t = R['LF']['primary']['t']
    if t >= 3:
        return 'aligned on the sky: LoTSS and FIRST sources 0.75-4 deg apart share their position angles (t >= +3)'
    if abs(t) < 2:
        return 'not aligned on the sky: no shared position angles between the two telescopes (|t| < 2)'
    return 'unresolved (2 <= |t| < 3, or t <= -3)'


# ------------------------------------------------------------------------------------------------ modes
def sample():
    L = load_lotss(False); F = load_first(False)
    S = setup(L, F)
    # check of the bearing convention: due east of a point on the equator has bearing +90 deg
    chk = float(np.degrees(bearing(unit(np.array([10.0]), np.array([0.0])), unit(np.array([11.0]), np.array([0.0])))[0]))
    import healpy as hp
    ovl = np.intersect1d(S['uL'], S['uF'])
    out = dict(files=dict(lotss=dict(path=os.path.relpath(LOTSS, ROOT), bytes=os.path.getsize(LOTSS), sha256=sha(LOTSS)),
                          first=dict(path=os.path.relpath(FIRST, ROOT), bytes=os.path.getsize(FIRST), sha256=sha(FIRST))),
               lotss=dict(rows=L['n_rows'], selected=int(len(L['ra'])), maj_median=float(np.median(L['maj']))),
               first=dict(rows=F['n_rows'], selected=int(len(F['ra'])), maj_median=float(np.median(F['maj']))),
               pixels=dict(lotss=int(len(S['uL'])), first=int(len(S['uF'])), overlap=int(len(ovl)),
                           overlap_deg2=float(len(ovl) * hp.nside2pixarea(CFG['nside'], degrees=True))),
               pairs={k: dict(pixel_pairs_primary=int(len(Q['primary']['ia'])), source_pairs_primary=Q['primary']['norm']) for k, Q in S['Q'].items()},
               bearing_east_check_deg=chk)
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def smooth_field(nside, fwhm_deg, seed):
    """a unit-amplitude spin-2 direction field coherent over ~fwhm: angle psi(p) of a Gaussian Q, U sky"""
    import healpy as hp
    ell = np.arange(3 * nside); cl = np.exp(-ell * (ell + 1) * np.radians(fwhm_deg) ** 2 / (8 * np.log(2)))
    np.random.seed(seed)
    _, Q, U = hp.synfast([cl * 0, cl, cl * 0, cl * 0], nside, new=True)
    return 0.5 * np.arctan2(U, Q)


def draw(psi, A, g, n):
    """PA offsets from the field with <cos 2 d> = A: density 1 + 2A cos 2d on (-90, 90] (rejection sampling)"""
    out = np.empty(n); k = 0
    while k < n:
        d = g.uniform(-np.pi / 2, np.pi / 2, 2 * (n - k)); u = g.uniform(0, 1 + 2 * A, 2 * (n - k))
        d = d[u < 1 + 2 * A * np.cos(2 * d)][: n - k]; out[k:k + len(d)] = d; k += len(d)
    return np.degrees(psi + out)


def synthetic():
    import healpy as hp
    L = load_lotss(False); F = load_first(False); S = setup(L, F)
    g = np.random.default_rng(CFG['seed'] + 5); res = {}
    nside_f = 128
    pL = hp.ang2pix(nside_f, L['ra'], L['dec'], lonlat=True); pF = hp.ang2pix(nside_f, F['ra'], F['dec'], lonlat=True)
    cases = [('none', 0.0, False), ('sky A=0.03', 0.03, False), ('sky A=0.06', 0.06, False), ('sky A=0.10', 0.10, False),
             ('instrumental A=0.10, separate fields', 0.10, True)]
    for name, A, sep in cases:
        ts = []; tLL = []; tFF = []; outc = {}
        for tr in range(6):
            f1 = smooth_field(nside_f, 2.0, 1000 + tr); f2 = smooth_field(nside_f, 2.0, 5000 + tr) if sep else f1
            paL = draw(f1[pL], A, g, len(pL)) if A else g.uniform(0, 180, len(pL))
            paF = draw(f2[pF], A, g, len(pF)) if A else g.uniform(0, 180, len(pF))
            R = null_test(S, L, F, paL, paF, 60, CFG['seed'] + 100 + tr)
            ts.append(R['LF']['primary']['t']); tLL.append(R['LL']['primary']['t']); tFF.append(R['FF']['primary']['t'])
            o = decide(R).split(':')[0]; outc[o] = outc.get(o, 0) + 1
        res[name] = dict(outcomes=outc, t_LF_mean=float(np.mean(ts)), t_LF_sd=float(np.std(ts)), t_LL_mean=float(np.mean(tLL)), t_FF_mean=float(np.mean(tFF)),
                         xi_expected_note='xi ~ A^2 x field correlation at 0.75-4 deg')
        print(name, json.dumps(res[name]), flush=True)
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    L = load_lotss(True); F = load_first(True); S = setup(L, F)
    R = null_test(S, L, F, L['pa'], F['pa'], CFG['nshuf'], CFG['seed'])
    t = R['LF']['primary']
    out = dict(config=CFG, n_lotss=int(len(L['pa'])), n_first=int(len(F['pa'])), results=R, decision=decide(R),
               bound95_xi_cross=float(max(t['value'] - t['null_mean'], 0.0) + 1.645 * t['null_sd']))
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps(dict(decision=out['decision'], LF=R['LF']['primary'], LL=R['LL']['primary'], FF=R['FF']['primary'], bound=out['bound95_xi_cross']), indent=1))


if __name__ == '__main__':
    {'sample': sample, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
