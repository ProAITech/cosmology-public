# -*- coding: utf-8 -*-
"""Reproduce the quasar-polarization manuscript (draft.md in this folder; Entry 175's part) from the raw files, in one command.

Checks the raw files (path, size, SHA-256), reruns the analyses behind the manuscript after setting the committed result files
aside, compares every number of each regenerated file with the committed one, prints the manuscript's headline numbers with the
file and key each comes from, and puts the committed files back (unless --keep).  The engine is code/reproduce_kit.py; the report
is written to entries/175-quasar-polarization-dust/work/reproduce_report.json (git-ignored).

Entry 182's test of region A1 on 20 quasars measured after 2005 read its catalogues in browser memory (VizieR J/A+A/606/A101 and
J/A+A/620/A68) and is not rerun here; its numbers are in Workbench section 182.

Run from the repository root, with Python 3 and numpy, scipy, astropy, healpy (requirements.txt):
  python3 -I entries/175-quasar-polarization-dust/reproduce.py            # about 15 minutes
  python3 -I entries/175-quasar-polarization-dust/reproduce.py --quick    # data checks and the headline table only
"""
import os, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'code'))
import reproduce_kit as K   # noqa: E402

E = 'entries/175-quasar-polarization-dust'
DATA = [
    ('data/planck-pr3-gnilc-dust/COM_CompMap_IQU-thermaldust-gnilc-unires_2048_R3.00.fits', 1811949120,
     '2d68599b73aa5034340c85eed89a5270b68aaa33dfd52a286b3a2c7320491f88', '175 (the dust foreground)', f'{E}/README.md'),
    ('data/hutsemekers-2005/qsos.tsv', 40046, '19573d69c6e2dee160b1662d6c1d322c6601287a4eb723db9ca177e58a183692',
     '175 (the 355 quasars)', f'{E}/README.md'),
    ('data/heiles-2000/catalog.tsv', 1981311, '092fb3d15ae0485de090976cf63ba467609ce7069ae123c542662a94a0c22200',
     '175 (the angle check on stars)', f'{E}/README.md'),
]
STEPS = [
    ('175', 'angle conventions on stars', f'{E}/qso_dust.py', ['stars'], [f'{E}/stars_check.json'], 2),
    ('175', 'the frozen test (Sections 3 and 4)', f'{E}/qso_dust.py', ['run'], [f'{E}/results.json'], 3),
    ('175', 'foreground against quasar polarization', f'{E}/explore.py', [], [f'{E}/explore.json'], 1),
    ('175', 'amplitude and aperture variants', f'{E}/variants.py', [], [f'{E}/variants.json'], 3),
    ('175', 'the two regions (Section 5)', f'{E}/regions.py', [], [f'{E}/regions.json'], 3),
    ('175', 'simulation with no cosmic alignment', f'{E}/simulate.py', [], [f'{E}/simulate.json'], 3),
    ('175', 'simulation by polarization band', f'{E}/simulate_bands.py', [], [f'{E}/simulate_bands.json'], 3),
]
HEADLINE = [
    ('quasars (355)', f'{E}/results.json', 'n'),
    ('link to the foreground, mean cos 2D (+0.230)', f'{E}/results.json', 'link.mean_cos2delta.0'),
    ('its error (0.038)', f'{E}/results.json', 'link.error'),
    ('alignment before correction, sigma (3.2)', f'{E}/results.json', 'alignment.f0.sigma_global'),
    ('alignment after correction, sigma (1.85)', f'{E}/results.json', 'alignment.f1.sigma_global'),
    ('its p (0.032)', f'{E}/results.json', 'alignment.f1.p_global'),
    ('foreground median p, % (0.16)', f'{E}/results.json', 'template.p_median'),
    ('quasar median p, % (1.4)', f'{E}/results.json', 'template.quasar_p_median'),
    ('share with foreground above a quarter (a fifth)', f'{E}/explore.json', 'foreground_over_quasar.above_quarter'),
    ('amplitude -10%: sigma (2.04)', f'{E}/variants.json', 'ratio.1.S'),
    ('amplitude +10%: sigma (1.61)', f'{E}/variants.json', 'ratio.3.S'),
    ('A1 new sample: in sector (27)', f'{E}/regions.json', 'regions.A1.new.measured.in_sector'),
    ('A1 new sample: of (40)', f'{E}/regions.json', 'regions.A1.new.n'),
    ('A1 new sample: P (0.0028)', f'{E}/regions.json', 'regions.A1.new.measured.P_binomial'),
    ('strongly polarized quasars: link (+0.19)', f'{E}/simulate_bands.json', 'data.3.mean_cos2delta'),
]

if __name__ == '__main__':
    K.run(ROOT, os.path.join(ROOT, E, 'work'), DATA, STEPS, HEADLINE, __doc__)
