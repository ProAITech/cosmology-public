# -*- coding: utf-8 -*-
"""Reproduce the lithium comment (code/neutron_li_comment_draft.md, Workbench Entry 170 and its checks) in one command.

Checks the one raw file (the PRyMordial archive, whose PRIMAT and NACRE II rate tables the PRIMAT scan reads), reruns the inquiry's
own scans after setting the committed result files aside (the injection scan in Entry 53's network, the PRIMAT and NACRE II rates,
other source shapes, fast protons), compares every number of each regenerated file with the committed one, prints the comment's
headline numbers with the file and key each comes from, and puts the committed files back (unless --keep).  The engine is
code/reproduce_kit.py; the report is written to code/work_neutron_li/reproduce_report.json (git-ignored).

With --with-prymordial it also reruns the scan inside PRyMordial itself (third-party code, github.com/vallima/PRyMordial; running it
was approved by the user on 21 November 2026), about 30 minutes, and compares its result file the same way.

First full run, 8 December 2026 (numpy 2.5.4, scipy 1.18.1; 80 minutes): every headline number identical; the fast-proton file
identical; 104 numbers in the three network files differ by more than one part in a million, all at the network solver's tolerance
(solve_ivp BDF, rtol 1e-7): the largest are the helium shifts dYp (about 1e-5), which differ by up to 1% of themselves, below 1e-7
in Yp; every other number agrees to 0.15% or better (code/work_neutron_li/reproduce_report.json lists the ten largest per file).

Run from the repository root, with Python 3 and numpy, scipy (requirements.txt):
  python3 -I code/neutron_li_reproduce.py                      # about 70 minutes
  python3 -I code/neutron_li_reproduce.py --quick              # data checks and the headline table only
  python3 -I code/neutron_li_reproduce.py --with-prymordial    # also the independent-code rerun
"""
import json, os, shutil, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, os.path.join(ROOT, 'code'))
import reproduce_kit as K   # noqa: E402

DATA = [
    ('data/prymordial/PRyMordial-main.zip', 1653114, 'e7d41823af285241d8bb28c19f40f772132176781b723d99e583bebce81d8074',
     '170 (PRIMAT and NACRE II rate tables; the PRyMordial rerun)', 'code/neutron_li_primat.py'),
]
STEPS = [
    ('170', 'the injection scan, Kawano rates (Section 2, Table 1)', 'code/neutron_li.py', [], ['code/neutron_li.json'], 10),
    ('170', 'PRIMAT and NACRE II rates (Table 2)', 'code/neutron_li_primat.py', [], ['code/neutron_li_primat.json'], 15),
    ('170', 'other source shapes', 'code/neutron_li_shapes.py', [], ['~code/neutron_li_shapes.json'], 40),
    ('170', 'other source shapes, hotter centres for the wide bursts', 'code/neutron_li_shapes.py', ['wide'], ['code/neutron_li_shapes.json'], 15),
    ('170', 'fast protons (Section 4)', 'code/neutron_li_protons.py', [], ['code/neutron_li_protons.json'], 0.1),
]
HEADLINE = [
    ('least D/H rise, Kawano rates (+37.5%)', 'code/neutron_li.json', 'network.2.D_rise'),
    ('least D/H rise, PRIMAT (+38.5%)', 'code/neutron_li_primat.json', 'primat.rows.2.D_rise'),
    ('least D/H rise, NACRE II (+36.9%)', 'code/neutron_li_primat.json', 'nacreii.rows.1.D_rise'),
    ('narrowest burst (+38.5%)', 'code/neutron_li_shapes.json', 'minimum_gaussian.D_rise'),
    ('decaying particle (+40.6%)', 'code/neutron_li_shapes.json', 'minimum_decay.D_rise'),
    ('PRyMordial, PRIMAT (+38.4%)', 'code/neutron_li_prymordial.json', 'primat_gaussian.3.D_rise'),
    ('PRyMordial, NACRE II (+36.7%)', 'code/neutron_li_prymordial.json', 'least_D_rise.D_rise'),
    ('helium-to-lithium cross-section ratio (0.58)', 'code/neutron_li_protons.json', 'above_threshold.ratio_pdg'),
    ('4He destroyed when lithium is cut to a third (47%)', 'code/neutron_li_protons.json', 'above_threshold.cases.2.He_destroyed_for_Li_to_a_third'),
    ('protons per H atom below 23 MeV (40)', 'code/neutron_li_protons.json', 'below_threshold.cases.3.protons_per_H_for_ln3'),
]


def prymordial(root, work):
    """the independent-code rerun: hold the committed result, run, compare, put the committed file back"""
    out = 'code/neutron_li_prymordial.json'; held = os.path.join(work, 'prymordial_committed.json')
    os.makedirs(work, exist_ok=True); shutil.copy2(os.path.join(root, out), held)
    try:
        sec = K.run_script(root, 'code/neutron_li_prymordial.py', [])
        diffs = K.compare(json.load(open(held)), json.load(open(os.path.join(root, out))), 1e-6)
        diffs = [d for d in diffs if 'seconds' not in str(d[0])]
        K.log('PRyMordial rerun:', 'identical within rtol' if not diffs else f'{len(diffs)} differences, e.g. {diffs[0][:2]}')
        return dict(same=not diffs, seconds=sec, differences=len(diffs), worst=diffs[:10])
    finally:
        shutil.copy2(held, os.path.join(root, out))


if __name__ == '__main__':
    K.run(ROOT, os.path.join(ROOT, 'code', 'work_neutron_li'), DATA, STEPS, HEADLINE, __doc__,
          extra=('--with-prymordial', 'also rerun the scan inside PRyMordial (third-party code, approved 21 November 2026)', prymordial))
