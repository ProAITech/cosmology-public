# -*- coding: utf-8 -*-
"""Entry 227 (power note, no frozen rule): can the foreground cosmic web tell whether the Faraday growth is intergalactic?
If the growth of RM scatter with quasar redshift (Entries 171-174; Entry 188's slope G = 62.8 +- 20.6 rad^2/m^4 per unit log10(1+z))
is made in intergalactic gas, sight lines through more foreground structure should scatter more.  DESI's photometric LRGs trace
that structure at z = 0.4-1.0 (Zhou et al. 2023, four tomographic bins, systematics-weighted overdensity maps).  This script reads
the union's positions, redshifts and RM errors only (no rotation measure) and the LRG maps, and estimates the power.
Data: data/desi-lrg-xcorr2023/ (https://data.desi.lbl.gov/public/papers/c3/lrg_xcorr_2023/v1/maps/{main_lrg,extended_lrg}/ and
  redshift_dist/; sizes and sha256 in power.json), and the union of Entry 174 through entries/196-depolarization-growth/sample.py.
Model: the slab 0.4 < z < 1.0 carries G * log10(2.0/1.4) of the variance of sources behind it (all of the growth intergalactic);
  that share scales as (1 + delta_m)^p along each sight line, delta_m the slab's projected matter overdensity in the aperture,
  delta_LRG = b delta_m (b = 2).  The aperture LRG overdensity is delta_t (signal) + shot noise; the split into halves recovers
  E[delta_t | upper half] - E[delta_t | lower half] = 2 * 0.798 * sigma_t^2 / sigma_o.
Run from the repository root:  .venv/bin/python -I entries/227-growth-cosmic-web/power.py
"""
import hashlib, json, os, sys
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '196-depolarization-growth'))
import sample as smp                                    # noqa: E402
D = os.path.join(ROOT, 'data', 'desi-lrg-xcorr2023')
G, B_LRG = 62.8, 2.0


def files():
    out = {}
    for dp, _, fs in os.walk(D):
        for f in sorted(fs):
            p = os.path.join(dp, f); out[os.path.relpath(p, ROOT)] = dict(size=os.path.getsize(p), sha256=hashlib.sha256(open(p, 'rb').read()).hexdigest())
    return out


def main():
    U, src, rows = smp.union()
    ra, dec = src['ra'][U['src']], src['dec'][U['src']]
    z, e = U['z'], U['e']                                 # U['d'] (the rotation measures) is not read
    th, ph = np.radians(90 - dec), np.radians(ra)
    rng = np.random.default_rng(227)
    out = dict(n_union=int(len(z)), files=files(), samples={})
    for samp in ('main_lrg', 'extended_lrg'):
        rec = {}; inall = np.ones(len(z), bool); aper = {r: [] for r in (5, 10, 20)}; rnd = {r: [] for r in (5, 10, 20)}
        # random positions inside the footprint, for the per-aperture variance and the shot-noise estimate
        for k in (1, 2, 3, 4):
            dl = hp.read_map(os.path.join(D, samp, f'lrg_s0{k}_del.hpx2048.fits.gz')); ms = hp.read_map(os.path.join(D, samp, f'lrg_s0{k}_msk.hpx2048.fits.gz'))
            nside = hp.get_nside(dl); pix = hp.ang2pix(nside, th, ph); inall &= ms[pix] > 0
            good = np.nonzero(ms > 0)[0]
            if k == 1:
                rp = good[rng.integers(0, len(good), 4000)]; rth, rph = hp.pix2ang(nside, rp)
            v = dl[good]; pos = v[v > -1]                      # occupied pixels: 1 + delta = w k / nbar, smallest step ~ 1/nbar
            nbar_est = float(1.0 / np.percentile(1 + pos, 5)) if len(pos) else float('nan')
            frac_empty = float(np.mean(v <= -0.999))
            rec[f'bin{k}'] = dict(pix_mean=float(v.mean()), pix_var=float(v.var()), frac_empty=frac_empty, nbar_pix_from_empty=float(-np.log(max(frac_empty, 1e-9))))
            for r in aper:
                for (tt, pp, store) in ((th, ph, aper[r]), (rth, rph, rnd[r])):
                    vals = np.empty(len(tt))
                    for i in range(len(tt)):
                        ip = hp.query_disc(nside, hp.ang2vec(tt[i], pp[i]), np.radians(r / 60))
                        mm = ms[ip] > 0
                        vals[i] = dl[ip][mm].mean() if mm.sum() > 0 else np.nan
                    store.append(vals)
            del dl, ms
        nbar = np.array([rec[f'bin{k}']['nbar_pix_from_empty'] for k in (1, 2, 3, 4)])
        for r in aper:
            A = np.nanmean(np.vstack(aper[r]), 0); R = np.nanmean(np.vstack(rnd[r]), 0)
            npix = 4 * np.pi * (1 - np.cos(np.radians(r / 60))) / hp.nside2pixarea(2048)
            shot = float(np.mean(1 / (nbar * npix)) / 4)          # 4-bin mean of independent Poisson terms
            so2 = float(np.nanvar(R)); st2 = max(so2 - shot, 0.0)
            behind = inall & (z > 1.0); front = inall & (z < 0.35)
            dV = {}
            for p in (1, 3):
                dV[p] = float(G * np.log10(2.0 / 1.4) * p / B_LRG * 2 * 0.798 * st2 / np.sqrt(so2))
            rec[f'aperture_{r}arcmin'] = dict(sigma_obs=float(np.sqrt(so2)), shot_var=shot, sigma_signal=float(np.sqrt(st2)),
                                             sightline_sigma=float(np.nanstd(A[inall])), expected_dV_p1=dV[1], expected_dV_p3=dV[3])
        rec['n_in_footprint'] = int(inall.sum()); rec['n_behind_z_gt_1'] = int((inall & (z > 1.0)).sum()); rec['n_front_z_lt_0.35'] = int((inall & (z < 0.35)).sum())
        # error of the variance difference between halves of the behind sample, from the union's own scale (no RM read):
        # V ~ 80 rad^2/m^4, kurtosis factor 1.5 for the MAD-based variance with Student-t tails
        nb = rec['n_behind_z_gt_1']; rec['sd_dV_halves_est'] = float(80 * np.sqrt(2 / (nb / 2)) * 1.5 * np.sqrt(2)) if nb else None
        out['samples'][samp] = rec
        print(samp, json.dumps({k: v for k, v in rec.items() if not k.startswith('bin')}, indent=0))
    out['slab_variance'] = float(G * np.log10(2.0 / 1.4))
    json.dump(out, open(os.path.join(HERE, 'power.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
