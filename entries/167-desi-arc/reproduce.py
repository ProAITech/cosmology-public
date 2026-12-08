# -*- coding: utf-8 -*-
"""Reproduce the Giant Arc manuscript (draft.md in this folder) from the raw catalogues, in one command.

Checks the raw files (path, size, SHA-256), reruns the analyses behind the manuscript after setting the committed result files
aside, compares every number of each regenerated file with the committed one, prints the manuscript's headline numbers with the
file and key each comes from, and puts the committed files back (unless --keep).  The engine is code/reproduce_kit.py; the report
is written to entries/167-desi-arc/work/reproduce_report.json (git-ignored).

Run from the repository root, with Python 3 and numpy, scipy, astropy (requirements.txt):
  python3 -I entries/167-desi-arc/reproduce.py            # about one minute
  python3 -I entries/167-desi-arc/reproduce.py --quick    # data checks and the headline table only
"""
import os, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'code'))
import reproduce_kit as K   # noqa: E402

E = 'entries/167-desi-arc'
DATA = [
    ('data/desi-dr1-mgii/MgII-Absorbers-DR1.fits', 65750400, '38c2e6281ce983a2b34b5810fdf0e3021cebaad3848cfc1cca974f185901bddf',
     '167 (the count and both follow-up counts)', f'{E}/README.md'),
    ('data/desi-dr1-qso/QSO_cat_iron_cumulative_v0.fits', 816203520, 'a65604303cc29af8865db9193a23934b2540591b16c5afd2a4bea2d61464aef4',
     '167 follow-up (members recovered)', 'entries/173-spice-desi-absorbers/README.md'),
]
STEPS = [
    ('167', 'the frozen count (Section 3, Figure 1)', f'{E}/desi_arc.py', [], [f'{E}/results.json'], 0.1),
    ('167', 'published members (Section 5)', f'{E}/ga_members.py', [], [f'{E}/ga_members.json'], 0.1),
    ('167', 'strong absorbers and member recovery (Section 4, Figure 2)', f'{E}/followup.py', [], [f'{E}/followup.json'], 0.2),
]
HEADLINE = [
    ('E at the Arc (-0.06)', f'{E}/results.json', 'primary.arc.E'),
    ('its Poisson error (0.12)', f'{E}/results.json', 'primary.arc.E_err_poisson'),
    ('95% limit on E (+0.18)', f'{E}/results.json', 'decision.limit95'),
    ('300 Mpc band: absorbers (118)', f'{E}/results.json', 'checks.wide_band_300.arc.N_band'),
    ('300 Mpc band: expected (126.4)', f'{E}/results.json', 'checks.wide_band_300.arc.N_exp'),
    ('strong absorbers: E (-0.09)', f'{E}/followup.json', 'A_ew06.arc.E'),
    ('strong absorbers: null mean (+0.01)', f'{E}/followup.json', 'A_ew06.null.mean'),
    ('strong absorbers: null sd (0.15)', f'{E}/followup.json', 'A_ew06.null.sd'),
    ('slice below, strong: E (+0.44)', f'{E}/followup.json', 'check_ew06_slice_below.arc.E'),
    ('slice below, strong: rank probability (0.038)', f'{E}/followup.json', 'check_ew06_slice_below.rank_p_upper'),
    ('members with a DESI quasar within 1 arcmin (37)', f'{E}/followup.json', 'B_members.N_m'),
    ('members recovered (21)', f'{E}/followup.json', 'B_members.N_r'),
    ('recovered after chance matches (0.65)', f'{E}/followup.json', 'B_members.chance_corrected_fraction'),
    ('DESI quasars in the field (80,701)', f'{E}/followup.json', 'B_members.field_quasars'),
    ('in the band: recovered (16)', f'{E}/followup.json', 'B_members.in_band.recovered'),
    ('main members (44)', f'{E}/ga_members.json', 'main'),
]

if __name__ == '__main__':
    K.run(ROOT, os.path.join(ROOT, E, 'work'), DATA, STEPS, HEADLINE, __doc__)
