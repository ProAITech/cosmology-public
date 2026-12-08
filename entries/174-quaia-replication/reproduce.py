# -*- coding: utf-8 -*-
"""Reproduce the Faraday-growth manuscript (draft.md in this folder) from the raw catalogues, in one command.

Checks the raw files (path, size, SHA-256), optionally (--from-raw) rebuilds Entry 171's SPICE-RACS caches from the 4.97 GB
table and compares them array by array with the caches the analyses used, reruns the analyses behind the manuscript (Entries
171, 173, 174, 177, 181 and 188) after setting the committed result files aside, compares every number of each regenerated file
with the committed one, prints the manuscript's headline numbers with the file and key each comes from, and puts the committed
files back (unless --keep).  The engine is code/reproduce_kit.py; the report is written to
entries/174-quaia-replication/work/reproduce_report.json (git-ignored).

Run from the repository root, with Python 3 and numpy, scipy, astropy (requirements.txt):
  python3 -I entries/174-quaia-replication/reproduce.py --from-raw
  python3 -I entries/174-quaia-replication/reproduce.py --quick      # data checks and the headline table only
"""
import os, shutil, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'code'))
import reproduce_kit as K   # noqa: E402

E171, E173, E174, E177, E181, E188 = ('entries/171-spice-faraday-redshift', 'entries/173-spice-desi-absorbers', 'entries/174-quaia-replication',
                                      'entries/177-pair-differences-redshift', 'entries/181-halo-faraday-budget', 'entries/188-two-band-faraday')
DATA = [
    ('data/spice-racs-dr2/spice-racs.dr2.fits.gz', 4968301262, 'a1a2f3c1d12a8a8b3aa8526d74b8e0115054f610e2e4186108f0f068005d0053',
     'all (through the cache)', f'{E171}/README.md'),
    ('data/milliquas-v8/milliquas.zip', 32701849, '9128d6aa91354d0ee1c83dde3ab8764a20d542aa82327e4a969a4357ba9ac984', '171, 174, 177',
     f'{E171}/README.md'),
    ('data/desi-dr1-qso/QSO_cat_iron_cumulative_v0.fits', 816203520, 'a65604303cc29af8865db9193a23934b2540591b16c5afd2a4bea2d61464aef4',
     '173, 174, 177', f'{E173}/README.md'),
    ('data/desi-dr1-mgii/MgII-Absorbers-DR1.fits', 65750400, '38c2e6281ce983a2b34b5810fdf0e3021cebaad3848cfc1cca974f185901bddf', '173',
     'entries/167-desi-arc/README.md'),
    ('data/quaia/quaia_G20.5.fits', 171020160, '9e357a760f2ff2db9417a6791fb71dc421ee30324301f22db898038c9e648584', '174, 177', f'{E174}/README.md'),
    ('data/lotss-dr2-rm/rmcat.tsv', 541193, 'fadda6dedea1c5105ffb792d7b7ccc36e5c5bb1b6e4857656c2ccf992fe51210', '188', f'{E188}/README.md'),
    ('data/erass1-clusters/erass1cl_primary_v3.2.fits.tgz', 23764095, 'f9e9e8f750a2831ac68dad1fb24a028b024c00d3b5879f7a5760af81fc9a40ca', '181',
     'entries/176-cluster-faraday-profile/README.md'),
    ('data/mcxc/table.tsv', 551285, '9ff800289c01547bce757b48af21cffbf40585139ab3d9ce553962b70d2e4948', '181',
     'entries/179-cluster-faraday-other-half/README.md'),
    ('data/psz2/HFI_PCCS_SZ-union_R2.08.fits.gz', 155324, 'afba0c3e2b7341579aa5b0212dd0ee4ae15ba19493329e2a4827d17db52053a5', '181',
     'entries/179-cluster-faraday-other-half/README.md'),
]
STEPS = [
    ('171', 'Milliquas quasars (test 1)', f'{E171}/spice_faraday_z.py', ['run'], [f'{E171}/results.json'], 5),
    ('171', 'its exploration', f'{E171}/explore.py', ['run'], [f'{E171}/explore.json'], 3),
    ('171', 'declination halves', f'{E171}/decsplit.py', [], [f'{E171}/decsplit.json'], 3),
    ('173', 'DESI quasars and Mg II absorbers (test 2)', f'{E173}/absorber_split.py', ['run'], [f'{E173}/results.json'], 5),
    ('173', 'its exploration', f'{E173}/explore.py', [], [f'{E173}/explore.json'], 2),
    ('174', 'Quaia quasars on new sources (test 3)', f'{E174}/quaia_growth.py', ['run'], [f'{E174}/results.json'], 5),
    ('174', 'the union of all three', f'{E174}/explore_union.py', [], [f'{E174}/explore_union.json'], 3),
    ('174', 'sky audit (dated note)', f'{E174}/audit_sky.py', [], [f'{E174}/audit_sky.json'], 3),
    ('177', 'component pairs', f'{E177}/pair_z.py', ['run'], [f'{E177}/results.json'], 4),
    ('181', 'the halo budget', f'{E181}/budget.py', [], [f'{E181}/results.json'], 3),
    ('188', 'two bands, 144 MHz and 0.9 GHz', f'{E188}/two_band.py', ['run'], [f'{E188}/results.json'], 3),
    ('188', 'its checks', f'{E188}/posthoc.py', [], [f'{E188}/posthoc.json'], 2),
]
HEADLINE = [
    ('test 1: quasars (4,867)', f'{E171}/results.json', 'primary.n'),
    ('test 1: t (3.8)', f'{E171}/results.json', 'primary.t'),
    ('test 2: quasars (3,842)', f'{E173}/results.json', 'counts.kept'),
    ('test 2: t (1.7)', f'{E173}/results.json', 'D.t'),
    ('test 2: absorber sight lines (973)', f'{E173}/results.json', 'counts.with_absorber'),
    ('test 2: slope drop without them (0.62)', f'{E173}/results.json', 'share.drop'),
    ('test 2: its sd (1.06)', f'{E173}/results.json', 'share.random_sd'),
    ('test 3: quasars (3,749)', f'{E174}/results.json', 'primary.n'),
    ('test 3: t (1.9)', f'{E174}/results.json', 'primary.t'),
    ('union: sight lines (10,449)', f'{E174}/results.json', 'reported_only.union_all.n'),
    ('union: t (3.5)', f'{E174}/results.json', 'reported_only.union_all.t'),
    ('three samples: weighted net slope (3.85)', f'{E174}/explore_union.json', 'combined_independent.weighted_mean'),
    ('three samples: its sd (0.96)', f'{E174}/explore_union.json', 'combined_independent.sd'),
    ('variance growth, z 0.7 to 2.4 (19)', f'{E174}/explore_union.json', 'variance.growth_first2_to_last2'),
    ('pairs: sources (650)', f'{E177}/results.json', 'pairs.n'),
    ('pairs: t (0.96)', f'{E177}/results.json', 'pairs.t'),
    ('pairs: ratio to unrelated screens (0.14)', f'{E177}/results.json', 'decision.ratio'),
    ('haloes: share of the growth (0.03)', f'{E181}/results.json', 'mass_function.1.share_of_growth'),
    ('two bands: sources (839)', f'{E188}/results.json', 'decision_stat.n'),
    ('two bands: t (+0.05)', f'{E188}/results.json', 'decision_stat.t'),
]


def rebuild_caches(root, work):
    """spice_faraday_z.py extract and explore.py extra write Entry 171's caches (spice_rm.npz, extra.npz) from the raw table;
    the caches in place are held aside, the rebuilt ones compared array by array, and the held ones put back"""
    w = os.path.join(root, E171, 'work'); out = {}
    for name, script, args in (('spice_rm.npz', f'{E171}/spice_faraday_z.py', ['extract']), ('extra.npz', f'{E171}/explore.py', ['extra'])):
        cur = os.path.join(w, name); held = cur + '.held'
        shutil.copy2(cur, held)
        try:
            K.run_script(root, script, args)
            same, _ = K.npz_same(cur, held)
            out[name] = same; K.log(f'rebuilt {name} equals the one the analyses used: {same}')
        finally:
            shutil.move(held, cur)
    out['same'] = all(out.values())
    return out


if __name__ == '__main__':
    K.run(ROOT, os.path.join(ROOT, E174, 'work'), DATA, STEPS, HEADLINE, __doc__,
          extra=('--from-raw', "rebuild Entry 171's SPICE-RACS caches from the raw table and compare them array by array", rebuild_caches))
