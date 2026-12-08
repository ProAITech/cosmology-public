# -*- coding: utf-8 -*-
"""Workbench Entry 225, after the frozen result.
1. Why the plain contrast is negative: the median |b| of each class, and D within latitude bands (20-35, 35-50, 50-90 deg), for the
   real groups and for the mean of 100 turns.
2. The claim's own data: the POSSUM pilot rotation measures (Anderson et al. 2024; read in Entry 224), all sources, with their
   foreground (median of the nearest 40 others beyond 0.4 deg), the same 1,046 groups and masks, classes A/B/F, and (a) the plain
   contrast D, as the paper measures it, and (b) D against 300 turns of the group list.
Run from the repository root:  .venv/bin/python -I entries/225-group-whim/posthoc.py, then with the argument 'theirs' (item 3) and 'fields' (item 4).
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, 'entries', '224-possum-clusters'))
import group_whim as GW
import possum_clusters as PC
c = GW.c


def band_table(S, d, keep, G, shift_list):
    l, b, e = S['l'][keep], S['b'][keep], S['e'][keep]; dd = d[keep]
    tree = cKDTree(c.gal_unit(l, b)); n = len(l); out = {}
    for lo, hi in ((20, 35), (35, 50), (50, 90.1)):
        m = (np.abs(b) >= lo) & (np.abs(b) < hi)
        real = GW.classes(GW.xmin(tree, n, G['l'], G['b'], G['th']))
        Dr = GW.D_of(dd[m], e[m], real[m])
        nulls = []
        for s in shift_list:
            cr = GW.classes(GW.xmin(tree, n, G['l'], G['b'], G['th'], shift=s))
            nulls.append(GW.D_of(dd[m], e[m], cr[m])[:2])
        nulls = np.array(nulls)
        out[f'{lo}-{int(hi)}'] = dict(counts=[int(((real == k) & m).sum()) for k in range(3)], D_A=float(Dr[0]), D_B=float(Dr[1]),
                                      null_A=[float(nulls[:, 0].mean()), float(nulls[:, 0].std())], null_B=[float(nulls[:, 1].mean()), float(nulls[:, 1].std())])
    real = GW.classes(GW.xmin(tree, n, G['l'], G['b'], G['th']))
    out['median_abs_b_by_class'] = [float(np.median(np.abs(b[real == k]))) for k in range(3)]
    return out


def main():
    rng = np.random.default_rng(2251)
    S, keep = GW.load_sample(); G, B = GW.groups()
    shifts = rng.uniform(10, 350, 100)
    out = dict(spice_bands=band_table(S, S['d'], keep, G, shifts))
    # the POSSUM pilot, all sources, Anderson et al.'s foreground
    T = PC.read_table(True); P = PC.merge(T, True)
    l, b = c.galactic(P['ra'], P['dec'])
    tr = cKDTree(c.unit(P['ra'], P['dec'])); dd, ii = tr.query(c.unit(P['ra'], P['dec']), k=120)
    sep = np.degrees(2 * np.arcsin(np.clip(dd / 2, 0, 1)))
    fg = np.array([np.median(P['peakRM'][ii[k][sep[k] > 0.4][:40]]) if (sep[k] > 0.4).sum() >= 40 else np.nan for k in range(len(l))])
    Sp = dict(l=l, b=b, e=P['e'], d=P['peakRM'] - fg)
    kp = np.isfinite(Sp['d']) & ~GW.masks(Sp)
    out['possum_masked'] = int((~GW.masks(Sp)).sum())
    R = GW.test(Sp, Sp['d'], kp, G, 300, 22501)
    out['possum'] = R
    out['possum_bands'] = band_table(Sp, Sp['d'], kp, G, shifts[:60])
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__' and len(sys.argv) == 1:
    main()


def their_groups():
    """3. The paper's own association: every POSSUM row carries its nearest group's position (RAndeg, DEndeg), angular splashback radius
    (nearr2td) and scaled impact parameter (nearb).  (a) Classes from nearb as published; (b) their group list rebuilt from the unique
    nearest groups, with their foreground, and D against 300 turns of that list (no cluster masks, as in the paper's own cuts)."""
    lines = [l.rstrip('\n') for l in open(PC.TAB, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    col = lambda k: np.array([float(l.split('\t')[H.index(k)]) if l.split('\t')[H.index(k)].strip() else np.nan for l in lines[3:]])
    ra, de, rm, e, gra, gde, r2d, nb = (col(k) for k in ('RAJ2000', 'DEJ2000', 'peakRM', 'e_peakRM', 'RAndeg', 'DEndeg', 'nearr2td', 'nearb'))
    l, b = c.galactic(ra, de)
    tr = cKDTree(c.unit(ra, de)); dd, ii = tr.query(c.unit(ra, de), k=120)
    sep = np.degrees(2 * np.arcsin(np.clip(dd / 2, 0, 1)))
    fg = np.array([np.median(rm[ii[k][sep[k] > 0.4][:40]]) if (sep[k] > 0.4).sum() >= 40 else np.nan for k in range(len(l))])
    d = rm - fg; ok = np.isfinite(d) & np.isfinite(nb)
    cls_pub = np.where(nb < 2, 0, np.where(nb < 7, 1, 2))
    Va = GW.D_of(d[ok], e[ok], cls_pub[ok])
    key = np.round(np.c_[gra, gde, r2d], 4); good = np.all(np.isfinite(key), axis=1)
    U = np.unique(key[good], axis=0)
    gl, gb = c.galactic(U[:, 0], U[:, 1])
    Gp = dict(l=gl, b=gb, th=U[:, 2])
    Sp = dict(l=l, b=b, e=e, d=d)
    R = GW.test(Sp, d, ok, Gp, 300, 22502)
    tree = cKDTree(c.gal_unit(l[ok], b[ok])); x = GW.xmin(tree, ok.sum(), Gp['l'], Gp['b'], Gp['th'])
    agree = float(np.mean(GW.classes(x) == cls_pub[ok]))
    return dict(rows=int(ok.sum()), groups_rebuilt=int(len(U)), published_classes=dict(counts=[int((cls_pub[ok] == k).sum()) for k in range(3)],
                V=Va[2], D_A=float(Va[0]), D_B=float(Va[1])), turned_null=R, class_agreement=agree,
                median_abs_b_by_class=[float(np.median(np.abs(b[ok][cls_pub[ok] == k]))) for k in range(3)])


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'theirs':
    o = json.load(open(os.path.join(HERE, 'posthoc.json')))
    o['their_groups'] = their_groups()
    json.dump(o, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(o['their_groups'], indent=1))


def field_block():
    """4. The paper's contrast with its own 55 groups (x = distance to the nearest group's centre over its nearr2td) and its foreground:
    the plain D, the V of each pilot field (SBID), where the far class lies, and a bootstrap over whole fields (1,000 resamplings), which
    carries the field-to-field differences the plain contrast ignores.  Also the same contrast with Tully's 1,046 groups."""
    lines = [l.rstrip('\n') for l in open(PC.TAB, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    col = lambda k: np.array([float(l.split('\t')[H.index(k)]) if l.split('\t')[H.index(k)].strip() else np.nan for l in lines[3:]])
    ra, de, rm, e, gra, gde, r2d, sb = (col(k) for k in ('RAJ2000', 'DEJ2000', 'peakRM', 'e_peakRM', 'RAndeg', 'DEndeg', 'nearr2td', 'SBID'))
    tr = cKDTree(c.unit(ra, de)); dd, ii = tr.query(c.unit(ra, de), k=120); sep = np.degrees(2 * np.arcsin(np.clip(dd / 2, 0, 1)))
    fg = np.array([np.median(rm[ii[k][sep[k] > 0.4][:40]]) if (sep[k] > 0.4).sum() >= 40 else np.nan for k in range(len(rm))]); d = rm - fg
    sgc = np.degrees(2 * np.arcsin(np.clip(np.linalg.norm(c.unit(ra, de) - c.unit(gra, gde), axis=1) / 2, 0, 1))); x = sgc / r2d
    ok = np.isfinite(d) & np.isfinite(x); cls = GW.classes(x)
    DA, DB, V = GW.D_of(d[ok], e[ok], cls[ok])
    l, b = c.galactic(ra, de); G, _ = GW.groups()
    xt = GW.xmin(cKDTree(c.gal_unit(l[ok], b[ok])), ok.sum(), G['l'], G['b'], G['th']); ct = GW.classes(xt)
    TA, TB, TV = GW.D_of(d[ok], e[ok], ct)
    fields = []
    for s in np.unique(sb[ok]):
        m = ok & (sb == s)
        if m.sum() >= 100:
            fields.append(dict(sbid=int(s), n=int(m.sum()), V=float(c.V_of(d[m], e[m])), A=int((cls[m] == 0).sum()), B=int((cls[m] == 1).sum()), F=int((cls[m] == 2).sum())))
    rng = np.random.default_rng(2253); us = np.unique(sb[ok]); bs = []
    for _ in range(1000):
        idx = np.concatenate([np.nonzero(ok & (sb == s))[0] for s in rng.choice(us, len(us))])
        a, bb, _ = GW.D_of(d[idx], e[idx], cls[idx]); bs.append((a, bb))
    bs = np.array(bs)
    Vf = np.array([f['V'] for f in fields])
    return dict(rows=int(ok.sum()), their_groups=dict(counts=[int((cls[ok] == k).sum()) for k in range(3)], V=V, D_A=float(DA), D_B=float(DB),
                field_block=dict(D_A=[float(np.nanmean(bs[:, 0])), float(np.nanstd(bs[:, 0]))], D_B=[float(np.nanmean(bs[:, 1])), float(np.nanstd(bs[:, 1]))])),
                tully_groups=dict(counts=[int((ct == k).sum()) for k in range(3)], V=TV, D_A=float(TA), D_B=float(TB)),
                fields=dict(n=len(fields), V_median=float(np.median(Vf)), V_sd=float(Vf.std()), V_range=[float(Vf.min()), float(Vf.max())],
                            far_fields_whole=[f for f in fields if f['F'] == f['n']]))


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'fields':
    o = json.load(open(os.path.join(HERE, 'posthoc.json')))
    o['field_block'] = field_block()
    json.dump(o, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(o['field_block'], indent=1))
