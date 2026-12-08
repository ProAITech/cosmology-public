# -*- coding: utf-8 -*-
"""Reproduce the CMB-spirals manuscript (draft.md in this folder) from the raw files, in one command.

Checks the raw files (path, size, SHA-256): the four Planck PR3 CMB maps, the common intensity mask and the checksummed read-out
of the galaxy samples (samples/readout.txt; the samples were selected in browser memory from VizieR, see the README).  Then it
prepares the maps, decodes the samples, reruns the nine stacks, the summary, the three radial profiles and the profile fits after
setting the committed result files aside, compares every number of each regenerated file with the committed one, prints the
manuscript's headline numbers with the file and key each comes from, and puts the committed files back (unless --keep).  The engine
is code/reproduce_kit.py; the report is written to entries/187-cmb-spirals/work/reproduce_report.json (git-ignored).

Run from the repository root, with Python 3 and numpy, scipy, healpy (requirements.txt):
  python3 -I entries/187-cmb-spirals/reproduce.py            # about an hour
  python3 -I entries/187-cmb-spirals/reproduce.py --quick    # data checks and the headline table only
"""
import os, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'code'))
import reproduce_kit as K   # noqa: E402

E = 'entries/187-cmb-spirals'
IRSA = 'https://irsa.ipac.caltech.edu/data/Planck/release_3/'
DATA = [
    ('data/planck-pr3-smica/COM_CMB_IQU-smica_2048_R3.00_full.fits', 2013312960,
     '60952c645eb33d151905ddf5837477e15ca02a3261feca4ceca3c3feece4f9ac', '187 (primary map)', IRSA + 'all-sky-maps/maps/component-maps/cmb/'),
    ('data/planck-pr3-nilc/COM_CMB_IQU-nilc_2048_R3.00_full.fits', 1610660160,
     '8f9a8533bc40b46b51b6437b8624dc523559c14bff38aee5df85500dbd4f9436', '187 (other maps)', IRSA + 'all-sky-maps/maps/component-maps/cmb/'),
    ('data/planck-pr3-sevem/COM_CMB_IQU-sevem_2048_R3.00_full.fits', 2013278400,
     '89cf9495c9ab289f0035d9dad0b187c93318f12d6201d014c4fbe27830515f87', '187 (other maps)', IRSA + 'all-sky-maps/maps/component-maps/cmb/'),
    ('data/planck-pr3-commander/COM_CMB_IQU-commander_2048_R3.00_full.fits', 1610660160,
     'fe0332e61087ab445656ef272b31578ca4b1edcc7c3784a7662577684e2685a4', '187 (other maps)', IRSA + 'all-sky-maps/maps/component-maps/cmb/'),
    ('data/planck-pr3-masks/COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits', 201335040,
     '23f49a3479073408b83a7f1bb2cca490d9be7f934b2e0e891524b6a1d06a5fc4', '187 (mask)', IRSA + 'ancillary-data/masks/'),
    (f'{E}/samples/readout.txt', 35337, '290b7eb2f82979755cb7e53ff0498df46ca563ad3e72742af9b224fea0c42829',
     '187 (the galaxy samples, as read out of the browser)', f'{E}/README.md'),
]
RUNS = [('P', 'smica_l5', 'the frozen test (Section 3)'), ('P', 'smica_l1', 'dipole only removed'), ('P', 'nilc_l5', 'NILC'),
        ('P', 'sevem_l5', 'SEVEM'), ('P', 'commander_l5', 'Commander'), ('P_dense', 'smica_l5', 'denser half'),
        ('P_large', 'smica_l5', 'larger half'), ('A_2MRS', 'smica_l5', 'the 2MRS control'), ('A_2MRS', 'smica_l1', 'the 2MRS control, dipole only')]
STEPS = ([('187', 'maps to work/ (about 500 MB)', f'{E}/prep_maps.py', [], [], 5),
          ('187', 'decode the samples from the read-out', f'{E}/decode.py', [], [], 1)] +
         [('187', f'stack: {s}, {m} ({what})', f'{E}/stack.py', ['run', s, m], [f'{E}/result_{s}_{m}.json'], 4) for s, m, what in RUNS] +
         [('187', 'summary', f'{E}/summarize.py', [], [f'{E}/results.json'], 1)] +
         [('187', f'radial profile: {s} (after the result)', f'{E}/radial.py', [s, 'smica_l5'], [f'{E}/radial_{s}_smica_l5.json'], 5)
          for s in ('P', 'P_dense', 'A_2MRS')] +
         [('187', 'profile fits (after the result)', f'{E}/radial_fit.py', [], [f'{E}/radial_fit.json'], 1)])
HEADLINE = [
    ('spirals used (3,583)', f'{E}/result_P_smica_l5.json', 'n_used'),
    ('disc minus annulus, uK (+0.04)', f'{E}/result_P_smica_l5.json', 'delta_top'),
    ('its sd from rotations, uK (2.99)', f'{E}/result_P_smica_l5.json', 'sd_delta_top'),
    ('95% bound on a cooling, uK (4.9)', f'{E}/result_P_smica_l5.json', 'upper95_cooling_top'),
    ('NILC: disc minus annulus', f'{E}/result_P_nilc_l5.json', 'delta_top'),
    ('SEVEM: disc minus annulus', f'{E}/result_P_sevem_l5.json', 'delta_top'),
    ('Commander: disc minus annulus', f'{E}/result_P_commander_l5.json', 'delta_top'),
    ("the claim's D statistic, t (+0.43)", f'{E}/result_P_smica_l5.json', 't_D'),
    ('2MRS control: galaxies selected (694)', f'{E}/result_A_2MRS_smica_l5.json', 'n_in'),
    ('2MRS control: used after the mask (630)', f'{E}/result_A_2MRS_smica_l5.json', 'n_used'),
    ('published profile fitted, uK (+1.17)', f'{E}/radial_fit.json', 'P.fade.delta'),
    ('its sd (1.73)', f'{E}/radial_fit.json', 'P.fade.sd'),
    ('top hat fitted, uK (-0.99)', f'{E}/radial_fit.json', 'P.top.delta'),
    ('its sd (0.86)', f'{E}/radial_fit.json', 'P.top.sd'),
]

if __name__ == '__main__':
    K.run(ROOT, os.path.join(ROOT, E, 'work'), DATA, STEPS, HEADLINE, __doc__)
