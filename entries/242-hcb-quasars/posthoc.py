"""Entry 242, post hoc (after the frozen result): the excess in the circles nearest the constellations Hercules and Corona Borealis
(RA 240-255 deg, Dec +28-30 deg, where the bursts' map puts the structure), from results.json.  No new count.
Run from the repository root:  python3 entries/242-hcb-quasars/posthoc.py   (writes posthoc.json)"""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, 'results.json')))
def sep(a, b, c, d):
    a, b, c, d = map(math.radians, (a, b, c, d))
    return math.degrees(math.acos(min(1, math.sin(b) * math.sin(d) + math.cos(b) * math.cos(d) * math.cos(a - c))))
out = {}
for r in ('22.3', '34.4'):
    rows = R['radii'][r]['all']
    for name, (ra, dec) in (('Corona Borealis (RA 240, Dec +30)', (240.0, 30.0)), ('Hercules (RA 255, Dec +27.75)', (255.0, 27.75))):
        best = min(rows, key=lambda x: sep(x[0], x[1], ra, dec))
        out[f'{r} deg, nearest {name}'] = dict(centre=[round(best[0], 2), round(best[1], 2)], offset_deg=round(sep(best[0], best[1], ra, dec), 2),
                                               Delta=round(best[2], 4), delta_H=round(best[3], 4), delta_L=round(best[4], 4))
    within = [x for x in rows if sep(x[0], x[1], 247.5, 29.0) < 15]
    out[f'{r} deg, all centres within 15 deg of RA 247.5, Dec +29'] = dict(n=len(within), max_Delta=round(max(x[2] for x in within), 4) if within else None,
                                                                          max_delta_H=round(max(x[3] for x in within), 4) if within else None)
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
