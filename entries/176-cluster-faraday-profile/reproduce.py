# -*- coding: utf-8 -*-
"""Reproduce the cluster-field manuscript (draft.md in this folder) from the raw catalogues, in one command.

Written for an independent rerun.  It
  1. checks every raw file the analyses read (path, size, SHA-256) against the values recorded in the entries' READMEs;
  2. optionally (--from-raw) rebuilds the SPICE-RACS cache from the 4.97 GB catalogue and checks it array by array against the
     cache the analyses used;
  3. runs each analysis behind the manuscript in its documented order (Entries 176, 178, 179, 180 and 193), after setting aside
     the committed result files;
  4. compares every number in each regenerated result file with the committed one (keys, list lengths, values);
  5. prints the manuscript's headline numbers with the file and key each comes from;
  6. puts the committed files back (unless --keep), so the working tree is unchanged.
The comparison is written to entries/176-cluster-faraday-profile/work/reproduce_report.json (git-ignored).
The engine is code/reproduce_kit.py; this file lists the raw files, the analyses and the manuscript's numbers.

Run from the repository root, with Python 3 and numpy, scipy, astropy (requirements.txt):
  python3 -I entries/176-cluster-faraday-profile/reproduce.py              # all steps, about 50 minutes
  python3 -I entries/176-cluster-faraday-profile/reproduce.py --quick      # data checks and the headline table only
  python3 -I entries/176-cluster-faraday-profile/reproduce.py --only 179,180
  python3 -I entries/176-cluster-faraday-profile/reproduce.py --from-raw   # also rebuild the SPICE-RACS cache (adds ~10 min)
Options: --keep leaves the regenerated result files in place; --rtol sets the relative tolerance for "same" (default 1e-6).
Numbers in the manuscript are quoted to two or three figures, so differences below 1e-4 cannot change them.
"""
import os, shutil, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'code'))
import reproduce_kit as K   # noqa: E402

E176 = 'entries/176-cluster-faraday-profile'
WORK = os.path.join(ROOT, E176, 'work')

DATA = [  # path, bytes, sha256, used by, where recorded
    ('data/spice-racs-dr2/spice-racs.dr2.fits.gz', 4968301262, 'a1a2f3c1d12a8a8b3aa8526d74b8e0115054f610e2e4186108f0f068005d0053',
     'all (through the cache)', 'entries/171-spice-faraday-redshift/README.md'),
    ('data/erass1-clusters/erass1cl_primary_v3.2.fits.tgz', 23764095, 'f9e9e8f750a2831ac68dad1fb24a028b024c00d3b5879f7a5760af81fc9a40ca',
     '176, 178, 180, 193 (unpacked to erass1cl_primary_v3.2.fits, 50,636,160 bytes)', f'{E176}/README.md'),
    ('data/mcxc/table.tsv', 551285, '9ff800289c01547bce757b48af21cffbf40585139ab3d9ce553962b70d2e4948', '179, 180, 193',
     'entries/179-cluster-faraday-other-half/README.md'),
    ('data/psz2/HFI_PCCS_SZ-union_R2.08.fits.gz', 155324, 'afba0c3e2b7341579aa5b0212dd0ee4ae15ba19493329e2a4827d17db52053a5', '179, 180, 193',
     'entries/179-cluster-faraday-other-half/README.md'),
    ('data/milliquas-v8/milliquas.zip', 32701849, '9128d6aa91354d0ee1c83dde3ab8764a20d542aa82327e4a969a4357ba9ac984', '180',
     'entries/171-spice-faraday-redshift/README.md'),
    ('data/desi-dr1-qso/QSO_cat_iron_cumulative_v0.fits', 816203520, 'a65604303cc29af8865db9193a23934b2540591b16c5afd2a4bea2d61464aef4', '180',
     'entries/173-spice-desi-absorbers/README.md'),
    ('data/quaia/quaia_G20.5.fits', 171020160, '9e357a760f2ff2db9417a6791fb71dc421ee30324301f22db898038c9e648584', '180',
     'entries/174-quaia-replication/README.md'),
]

E178, E179, E180, E193 = ('entries/178-cluster-field-evolution', 'entries/179-cluster-faraday-other-half',
                          'entries/180-cluster-faraday-background', 'entries/193-bright-sources')
STEPS = [  # entry, what, script, arguments, result files it writes (compared), minutes
    ('176', 'the frozen test (Section 3, Table 1)', f'{E176}/cluster_rm.py', ['run'], [f'{E176}/results.json'], 8),
    ('176', 'mass quarters and tails (Section 3)', f'{E176}/explore.py', [], [f'{E176}/explore.json'], 8),
    ('176', 'variants of the cuts', f'{E176}/variants.py', [], [f'{E176}/variants.json'], 4),
    ('176', 'cluster members and the field (Section 4)', f'{E176}/model.py', [], [f'{E176}/model.json'], 3),
    ('176', 'field errors', f'{E176}/model_errors.py', [], [f'{E176}/model_errors.json'], 3),
    ('176', 'field under other assumptions', f'{E176}/model_variants.py', [], [f'{E176}/model_variants.json'], 3),
    ('176', 'X-COP density shape', f'{E176}/model_xcop.py', [], [f'{E176}/model_xcop.json'], 2),
    ('176', 'reversal length from depolarization', f'{E176}/coherence.py', [], [f'{E176}/coherence.json'], 1),
    ('176', 'component pairs', f'{E176}/coherence2.py', ['run'], [f'{E176}/coherence2.json'], 3),
    ('176', 'support against gravity (Section 4)', f'{E176}/hydrostatic.py', [], [f'{E176}/hydrostatic.json'], 1),
    ('176', 'the estimator of Sharma et al. (Section 4, Figure 2)', f'{E176}/sharma.py', ['run'], [f'{E176}/sharma.json'], 2),
    ('176', 'its checks', f'{E176}/sharma_posthoc.py', [], [f'{E176}/sharma_posthoc.json'], 3),
    ('178', 'field at higher redshift', f'{E178}/field_z.py', ['run'], [f'{E178}/results.json'], 5),
    ('179', 'the other half of the sky', f'{E179}/other_half.py', ['run'], [f'{E179}/results.json'], 4),
    ('179', 'its mass halves', f'{E179}/mass_halves.py', [], [f'{E179}/mass_halves.json'], 2),
    ('180', 'sources behind the clusters', f'{E180}/background.py', ['run'], [f'{E180}/results.json'], 4),
    ('193', 'bright sources', f'{E193}/bright.py', ['run'], [f'{E193}/results.json'], 4),
    ('193', 'its checks', f'{E193}/posthoc.py', [], [f'{E193}/posthoc.json'], 2),
    ('193', 'flux', f'{E193}/posthoc_flux.py', [], [f'{E193}/posthoc_flux.json'], 2),
]

HEADLINE = [  # what the manuscript says, file, key path
    ('clusters kept (9,050)', f'{E176}/results.json', 'clusters.kept'),
    ('sources at |b| >= 20 deg (92,169)', f'{E176}/results.json', 'counts.kept'),
    ('V inside R500 (179)', f'{E176}/results.json', 'ranges.A.V'),
    ('rotated-cluster null mean (74)', f'{E176}/results.json', 'ranges.A.null_mean'),
    ('rotated-cluster null sd (11)', f'{E176}/results.json', 'ranges.A.null_sd'),
    ('excess inside R500 (106)', f'{E176}/results.json', 'ranges.A.excess_variance'),
    ('t inside R500 (9.8)', f'{E176}/results.json', 'ranges.A.t'),
    ('t against the shuffled null (13)', f'{E176}/results.json', 'reported_only.permutation_null.A.t'),
    ('95% bound on excess, 1-2 R500 (11.06 -> 3.3 rad/m2)', f'{E176}/results.json', 'ranges.B.upper95_excess_variance'),
    ('95% bound on excess, 2-4 R500 (7.05 -> 2.7 rad/m2)', f'{E176}/results.json', 'ranges.C.upper95_excess_variance'),
    ('inner half of R500 (175 +- 22)', f'{E176}/results.json', 'reported_only.profile.0.excess_variance'),
    ('outer half of R500 (80 +- 12)', f'{E176}/results.json', 'reported_only.profile.1.excess_variance'),
    ('just outside R500 (6 +- 10)', f'{E176}/results.json', 'reported_only.profile.2.excess_variance'),
    ('mass exponent (0.86)', f'{E176}/explore.json', 'mass_scaling.exponent'),
    ('sources at 0.5-1 R500 (368)', f'{E176}/model.json', 'members.ranges.1.n'),
    ('expected without members (382)', f'{E176}/model.json', 'members.ranges.1.expected_without_members'),
    ('B at 0.75 R500, Lambda = 10 kpc (2.0)', f'{E176}/model_errors.json', 'fits.eta_0.5.corrected.B_0p75'),
    ('lowest model variant (1.83)', f'{E176}/model_variants.json', 'range.lowest'),
    ('component pairs inside R500 (190)', f'{E176}/coherence2.json', 'pairs.cases.0.V_pair'),
    ('reversal length upper bound, kpc (117)', f'{E176}/coherence2.json', 'pairs.lambda_upper_kpc_95'),
    ('Sharma estimator S/N (2.9)', f'{E176}/sharma.json', 'S1.snr'),
    ('largest field share with X-COP (0.20)', f'{E176}/hydrostatic.json', 'largest_field_plus_xcop'),
    ('field ratio far/near half (0.18)', f'{E178}/results.json', 'ratio.rho'),
    ('other half: clusters (1,101)', f'{E179}/results.json', 'clusters.clusters'),
    ('other half: excess (141 +- 20)', f'{E179}/results.json', 'ranges.A.excess_variance'),
    ('other half: t (7.1)', f'{E179}/results.json', 'ranges.A.t'),
    ('other half: ratio to the mass relation (0.93)', f'{E179}/results.json', 'reported_only.amplitude.ratio'),
    ('behind the clusters: sources (74)', f'{E180}/results.json', 'ranges.A.n'),
    ('behind the clusters: excess (137 +- 29)', f'{E180}/results.json', 'ranges.A.excess_variance'),
    ('behind the clusters: t (4.8)', f'{E180}/results.json', 'ranges.A.t'),
    ('without bright sources: excess inside R500 (90.1)', f'{E193}/results.json', 'consequence_176.without_bright_and_8arcmin.ranges.A.excess_variance'),
    ('without bright sources: t (8.33)', f'{E193}/results.json', 'consequence_176.without_bright_and_8arcmin.ranges.A.t'),
]
def rebuild_cache(root, work):
    """cluster_rm.py extract writes entries/176-.../work/spice_rm.npz from the raw table; compare it with Entry 171's cache"""
    new = os.path.join(WORK, 'spice_rm.npz'); old = os.path.join(ROOT, 'entries', '171-spice-faraday-redshift', 'work', 'spice_rm.npz')
    held = None
    if os.path.exists(new):
        held = new + '.held'; shutil.move(new, held)
    K.run_script(root, f'{E176}/cluster_rm.py', ['extract'])
    out = dict(rebuilt=new, used_by_analyses=old)
    if os.path.exists(old):
        out['same'], out['arrays'] = K.npz_same(new, old)
        K.log('rebuilt cache equals the one the analyses used:', out['same'])
        os.remove(new)                                  # the analyses read Entry 171's cache, as published
    else:
        out['same'] = None; K.log('no earlier cache; the rebuilt one will be used')
    if held:
        shutil.move(held, new)
    return out


if __name__ == '__main__':
    K.run(ROOT, WORK, DATA, STEPS, HEADLINE, __doc__,
          extra=('--from-raw', 'rebuild the SPICE-RACS cache from the raw table and compare it array by array', rebuild_cache))
