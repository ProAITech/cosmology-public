# -*- coding: utf-8 -*-
"""Is the near-disc odd Faraday rotation a radial current sheet in the midplane?  A check on data already seen (8 December 2026).

Entry 222 found that two thirds to four fifths of the antisymmetric (odd in b) Faraday sky at |b| >= 10 deg is made within
about half a kiloparsec of the disc, and asked whether that is nearby clouds or a field reversing across the midplane, which
by Ampere's law carries a radial current sheet (the disc leg of Alfven's galactic circuit).  A sheet uniform over the local few
hundred parsecs adds the same pattern everywhere on the sky:

    O_sheet(l, b) = A sgn(b) cot|b| (cos l_B cos l + sin l_B sin l),

with l_B the field direction (azimuthal, l_B = 90 deg, for a sheet in a disc that rotates).  Two checks:
  1. sky:     fit the odd part of the Galactic Faraday sky at |b| = 15-50 deg with that form, in all and by 30-deg blocks of l
              (a uniform sheet gives the same A in every block);
  2. pulsars: for pulsars within d_max of the Sun at |b| >= b_min (outside globular clusters), the robust fit
              RM = f_e E + f_o O + a T, with E, O the even and odd sky at the pulsar (O taken in the pulsar's hemisphere) and
              T = sgn(b) cot|b| sin l.  If the odd sky is O = A_s T + C, with C the rest (clouds, rings) seen by the pulsar with
              share g, the pulsar sees A_s T + g C = g O + A_s (1 - g) T, so the fit returns f_o = g and a = A_s (1 - g);
              a one-sided 95% bound on a gives A_s < a_95 / (1 - f_o).

Data (both already read by Entry 222):
  data/faraday-sky-2020/faraday2020v2.fits   Hutschenreuter et al. 2022 (A&A 657, A43), MPA,
      https://wwwmpa.mpa-garching.mpg.de/ift/data/faraday2020/faraday2020v2.fits, 25,174,080 bytes,
      sha256 2540555659ddaf2fd9e44143c4ee5778dd04c922350b69f3fb3b759241aa97a0
  data/atnf-psrcat/psrcat_tar/psrcat.db       ATNF Pulsar Catalogue v2.9.0 (Manchester et al. 2005), read by
      entries/210-bubble-pulsars/pulsars.py through entries/222-halo-rings-pulsars/rings.py (DIST_A, else DIST_DM)

Run from the repository root:  .venv/bin/python -I entries/222-halo-rings-pulsars/sheet_check.py   (writes sheet_check.json)
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, 'entries', '210-bubble-pulsars'))
import rings as R   # noqa: E402

SEED, NBOOT = 8122026, 2000
GUM = dict(l=(240.0, 290.0), bmax=25.0)          # Gum Nebula and Vela region, masked in one variant
NE0, HNE = 0.014, 1.83                           # thick-disc electrons (Gaensler et al. 2008), cm^-3 and kpc
R0_KPC, KPC_M = 8.3, 3.0857e19
MU0 = 4e-7 * np.pi


def sky(m):
    L, B = np.meshgrid(np.arange(1, 360, 2.0), np.arange(15, 51, 2.0)); L, B = L.ravel(), B.ravel()
    N, S = R.mapval(m, L, B), R.mapval(m, L, -B)
    O = 0.5 * (N - S); cb = 1 / np.tan(np.radians(B))
    X = np.stack([cb * np.cos(np.radians(L)), cb * np.sin(np.radians(L))], 1)
    c = np.linalg.lstsq(X, O, rcond=None)[0]; p = X @ c
    out = dict(grid='l 1-359 step 2, |b| 15-49 step 2 deg', A=float(np.hypot(*c)), l_B=float(np.degrees(np.arctan2(c[1], c[0])) % 360),
               share_of_odd_variance=float(1 - np.sum((O - p) ** 2) / np.sum(O ** 2)), blocks=[])
    lw = np.where(L > 180, L - 360, L)
    for name, sel in (('inner |l|<60', np.abs(lw) < 60), ('outer |l|>=120', np.abs(lw) >= 120)):
        out[name] = dict(rms_odd=float(np.sqrt(np.mean(O[sel] ** 2))), rms_template=float(np.sqrt(np.mean(p[sel] ** 2))))
    for l0 in range(-180, 180, 30):
        s = (lw >= l0) & (lw < l0 + 30); sl = float(np.mean(np.sin(np.radians(L[s]))))
        out['blocks'].append(dict(l=[l0, l0 + 30], mean_sin_l=sl, A_block=float(np.mean(O[s] / cb[s]) / sl)))
    return out


def pulsar_fit(m, P, dmax, bmin, gum_mask, rng):
    sel = [p for p in P if abs(p['b']) >= bmin and p['d'] < dmax and
           not (gum_mask and GUM['l'][0] <= p['l'] < GUM['l'][1] and abs(p['b']) < GUM['bmax'])]
    l = np.array([p['l'] for p in sel]); b = np.array([p['b'] for p in sel]); rm = np.array([p['rm'] for p in sel])
    N, S = R.mapval(m, l, np.abs(b)), R.mapval(m, l, -np.abs(b))
    E, O = 0.5 * (N + S), 0.5 * (N - S) * np.sign(b)
    T = np.sin(np.radians(l)) / np.tan(np.radians(np.abs(b))) * np.sign(b)
    X = np.stack([E, O, T], 1)
    beta = R.huber_fit(X, rm)
    bs = np.array([R.huber_fit(X[i], rm[i]) for i in (rng.integers(0, len(rm), len(rm)) for _ in range(NBOOT))])
    sd = bs.std(0); a95 = float(beta[2] + 1.645 * sd[2]); g = float(beta[1])
    return dict(d_max_kpc=dmax, b_min_deg=bmin, gum_masked=gum_mask, n=len(rm), north=int((b > 0).sum()),
                f_e=float(beta[0]), f_e_sd=float(sd[0]), f_o=g, f_o_sd=float(sd[1]), a=float(beta[2]), a_sd=float(sd[2]),
                a_upper95=a95, A_sheet_upper95=(a95 / (1 - g) if g < 0.9 else None), corr_O_T=float(np.corrcoef(O, T)[0, 1]))


def current(A_rm, h_kpc, ne_uniform=None):
    """sheet amplitude (rad/m^2 at cot|b| = 1) -> field in a layer of height h above and below, and the radial current
    crossing the solar circle: B = A / (0.812 N_col), K = 2 B / mu0, I = 2 pi R0 K.  N_col from the thick disc (NE0, HNE),
    or from a uniform density ne_uniform (0.025 cm^-3 is the density section 222 used)"""
    if ne_uniform is None:
        ncol = NE0 * HNE * 1000 * (1 - np.exp(-h_kpc / HNE))        # pc cm^-3
    else:
        ncol = ne_uniform * h_kpc * 1000
    B_uG = A_rm / (0.812 * ncol)
    I = 2 * np.pi * R0_KPC * KPC_M * 2 * B_uG * 1e-10 / MU0
    return dict(h_kpc=h_kpc, ne_uniform=ne_uniform, N_col=float(ncol), B_uG=float(B_uG), I_A=float(I))


def main():
    rng = np.random.default_rng(SEED)
    m, _ = R.load_map()
    P = [p for p in R.pulsars() if not p['gc'] and np.isfinite(p['d'])]
    out = dict(note='check on data already seen; Workbench section 222, dated note of 8 December 2026', sky=sky(m), pulsars=[])
    for dmax in (0.5, 0.7, 1.0):
        for bmin in (10.0, 15.0):
            for gm in (False, True):
                out['pulsars'].append(pulsar_fit(m, P, dmax, bmin, gm, rng))
    main_fit = next(f for f in out['pulsars'] if f['d_max_kpc'] == 1.0 and f['b_min_deg'] == 15.0 and not f['gum_masked'])
    Ab = main_fit['A_sheet_upper95']
    out['bound'] = dict(fit='d < 1 kpc, |b| >= 15 deg', A_sheet_upper95=Ab, share_of_sky_template=Ab / out['sky']['A'],
                        layers=[current(Ab, h) for h in (0.1, 0.3, 0.5)] + [current(Ab, 0.5, 0.025)],
                        for_whole_template=[current(out['sky']['A'], h) for h in (0.1, 0.3, 0.5)])
    json.dump(out, open(os.path.join(HERE, 'sheet_check.json'), 'w'), indent=1)
    s = out['sky']
    print('sky: A %.1f rad/m2, l_B %.0f, share %.2f; inner rms %.1f, outer rms %.1f' % (s['A'], s['l_B'], s['share_of_odd_variance'],
          s['inner |l|<60']['rms_odd'], s['outer |l|>=120']['rms_odd']))
    print('blocks', ' '.join('%d:%.1f' % (x['l'][0], x['A_block']) for x in s['blocks']))
    for f in out['pulsars']:
        print('d<%.1f |b|>=%2d gum_masked=%-5s n %3d f_e %.2f±%.2f f_o %.2f±%.2f a %+5.1f±%.1f a95 %+5.1f A_sheet<%s' % (
            f['d_max_kpc'], f['b_min_deg'], f['gum_masked'], f['n'], f['f_e'], f['f_e_sd'], f['f_o'], f['f_o_sd'], f['a'], f['a_sd'],
            f['a_upper95'], 'n/a' if f['A_sheet_upper95'] is None else '%.1f' % f['A_sheet_upper95']))
    print('bound', json.dumps(out['bound'], indent=0))


if __name__ == '__main__':
    main()
