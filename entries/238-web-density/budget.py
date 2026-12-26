# -*- coding: utf-8 -*-
"""Entry 238 / dated note in Workbench section 237: how much rotation-measure variance could a void's emptiness remove?  Positions and
catalogue numbers only.  The mean chord through the interior (projected radius < 0.7 R) of a sphere of the median effective radius,
as a share of the void catalogue's depth (comoving 677.4 Mpc/h to z = 0.24, the FITS header's DLIMU), times the share of
RM variance the gas there would lose at a density contrast 1 + delta = 0.2-0.3 with variance per length proportional to (1 + delta)^2,
applied to an upper limit on the intergalactic variance: the whole Faraday growth out to z ~ 3 (about 25 rad^2/m^4, Entries 171-174)
placed inside z < 0.24.  Compared with Entry 237's reported interior deficit, 6.3 +- 2.7 rad^2/m^4.
"""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = 15.24                                    # median R_EFF, Mpc/h (Entry 237's power.json)
chord = (4 / 3) * (1 - 0.51 ** 1.5) / 0.49 * R  # area-weighted mean chord over projected radius < 0.7 R
depth = 677.4
share = chord / depth
out = dict(mean_chord_Mpc_h=chord, share_of_slab=share)
for onepd in (0.2, 0.3):
    lost = share * (1 - onepd ** 2)
    out[f'variance_removed_at_1+delta_{onepd}'] = dict(share=lost, rad2m4_if_all_25_inside=25 * lost)
deficit, sd = 6.3, 2.7
mx = max(v['rad2m4_if_all_25_inside'] for k, v in out.items() if k.startswith('variance'))
out['observed'] = dict(deficit=deficit, sd=sd, max_void_share=mx / deficit, sigma_beyond_void_max=(deficit - mx) / sd)
json.dump(out, open(os.path.join(HERE, 'budget.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
