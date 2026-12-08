# -*- coding: utf-8 -*-
"""Shared engine for the manuscripts' one-command reproductions (entries/*/reproduce.py).

A manuscript's reproduce.py lists
  DATA      raw files: (path, bytes, sha256, used by, where the checksum is recorded)
  STEPS     analyses in their documented order: (entry, what, script, arguments, result files it writes, minutes)
  HEADLINE  numbers quoted in the manuscript: (label with the quoted value, result file, key path)
and calls run(...).  The engine checks the raw files, sets the committed result files aside, reruns each analysis, compares every
number of each regenerated file with the committed one (keys, list lengths, values to a relative tolerance), prints the headline
numbers with the file and key each comes from, puts the committed files back (unless --keep), and writes a JSON report.
Key paths are dot-separated; a key that itself contains dots (for example 'eta_0.5') is matched whole; list items by index.
"""
import argparse, hashlib, json, os, shutil, subprocess, sys, time

SKIP_KEYS = {'seconds', 'generated', 'elapsed', 'time', 'date', 'started', 'finished'}


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(chunk), b''):
            h.update(b)
    return h.hexdigest()


def get_path(d, path):
    parts = path.split('.'); out = d; i = 0
    while i < len(parts):
        for j in range(len(parts), i, -1):              # longest key first
            key = '.'.join(parts[i:j])
            if isinstance(out, list) and key.isdigit():
                out = out[int(key)]; i = j; break
            if isinstance(out, dict) and key in out:
                out = out[key]; i = j; break
        else:
            raise KeyError(path)
    return out


def compare(a, b, rtol, path='', out=None):
    """every difference between two JSON trees: (path, kind, committed, rerun, relative difference)"""
    out = [] if out is None else out
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in SKIP_KEYS:
                continue
            if k not in a or k not in b:
                out.append((f'{path}.{k}', 'missing in ' + ('rerun' if k not in b else 'committed'), None, None, None))
            else:
                compare(a[k], b[k], rtol, f'{path}.{k}', out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((path, f'length {len(a)} vs {len(b)}', None, None, None))
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, rtol, f'{path}[{i}]', out)
    elif isinstance(a, (bool, str)) or isinstance(b, (bool, str)) or a is None or b is None:
        if a != b:
            out.append((path, 'differs', a, b, None))
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if a != b:
            r = abs(a - b) / max(abs(a), abs(b), 1e-300)
            if r > rtol:
                out.append((path, 'value', a, b, r))
    else:
        out.append((path, f'type {type(a).__name__} vs {type(b).__name__}', None, None, None))
    return out


def npz_same(path_a, path_b):
    """compare two .npz caches array by array: the same names, shapes, dtypes and values (NaN equals NaN in float arrays);
    returns (all equal, {name: equal})"""
    import numpy as np
    A, B = np.load(path_a), np.load(path_b)
    per = {}
    for k in sorted(set(A.files) | set(B.files)):
        if k not in A.files or k not in B.files:
            per[k] = False; continue
        a, b = A[k], B[k]
        per[k] = bool(a.shape == b.shape and a.dtype == b.dtype and
                      np.array_equal(a, b, equal_nan=a.dtype.kind in 'fc'))
    return all(per.values()), per


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def run_script(root, script, args):
    cmd = [sys.executable, '-I', os.path.join(root, script)] + list(args)
    t0 = time.time(); r = subprocess.run(cmd, cwd=root, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'{script} {" ".join(args)} failed:\n{r.stderr[-3000:]}')
    return round(time.time() - t0)


def check_data(root, data, quick):
    rows = []
    for path, size, sha, used, where in data:
        p = os.path.join(root, path)
        if not os.path.exists(p):
            rows.append(dict(path=path, ok=False, note='missing')); log('MISSING', path); continue
        s = os.path.getsize(p)
        if s != size:
            rows.append(dict(path=path, ok=False, note=f'size {s} against {size}')); log('SIZE DIFFERS', path); continue
        if quick and size > 1e9:
            rows.append(dict(path=path, ok=True, note='size checked; checksum skipped with --quick')); log('size ok (checksum skipped)', path); continue
        h = sha256(p); ok = h == sha
        rows.append(dict(path=path, ok=ok, sha256=h, expected=sha, used_by=used, recorded_in=where))
        log('ok ' if ok else 'CHECKSUM DIFFERS', path)
    return rows


def run(root, work, data, steps, headline, doc, extra=None):
    """extra: optional {'flag': ('--from-raw', help, function(root, work) -> dict)} run after the data check"""
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--quick', action='store_true', help='data checks and the headline table only')
    ap.add_argument('--keep', action='store_true', help='leave the regenerated result files in place')
    ap.add_argument('--only', default='', help='comma-separated entry numbers')
    ap.add_argument('--rtol', type=float, default=1e-6)
    if extra:
        ap.add_argument(extra[0], action='store_true', help=extra[1])
    a = ap.parse_args()
    os.makedirs(work, exist_ok=True)
    report = dict(started=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), python=sys.version.split()[0], rtol=a.rtol)
    try:
        import numpy, scipy, astropy
        report['versions'] = dict(numpy=numpy.__version__, scipy=scipy.__version__, astropy=astropy.__version__)
    except ImportError as e:
        report['versions'] = str(e)
    log('1. raw files'); report['data'] = check_data(root, data, a.quick)
    if extra and getattr(a, extra[0].lstrip('-').replace('-', '_')) and not a.quick:
        log('2.', extra[1]); report['extra'] = extra[2](root, work)
    sel = [s for s in steps if not a.only or s[0] in a.only.split(',')]
    report['steps'] = []; hold = os.path.join(work, 'committed_' + time.strftime('%Y%m%d%H%M%S'))
    if not a.quick:
        log(f'3. {len(sel)} analyses, about {sum(s[5] for s in sel)} minutes')
        for entry, what, script, args, outs, mins in sel:
            for o in (x.lstrip('~') for x in outs):            # held once, before the first step that writes it
                if not os.path.exists(os.path.join(hold, o)):
                    os.makedirs(os.path.dirname(os.path.join(hold, o)), exist_ok=True); shutil.copy2(os.path.join(root, o), os.path.join(hold, o))
            log(f'   Entry {entry}: {what} ({script} {" ".join(args)}, about {mins} min)')
            rec = dict(entry=entry, what=what, script=script, args=list(args))
            try:
                rec['seconds'] = run_script(root, script, args)
                for o in (x for x in outs if not x.startswith('~')):   # '~' marks a file a later step completes: held, not compared
                    old = json.load(open(os.path.join(hold, o))); new = json.load(open(os.path.join(root, o)))
                    diffs = compare(old, new, a.rtol)
                    rec.setdefault('outputs', {})[o] = dict(differences=len(diffs), worst=sorted(diffs, key=lambda d: -(d[4] or 1))[:10])
                    log(f'      {o}: ' + ('identical within rtol' if not diffs else f'{len(diffs)} differences, e.g. {diffs[0][:2]}'))
            except Exception as e:
                rec['error'] = str(e)[-2000:]; log('      FAILED:', str(e).splitlines()[0])
            report['steps'].append(rec)
    log('4. headline numbers (from the regenerated files)' if not a.quick else '4. headline numbers (from the committed files)')
    report['headline'] = []
    for label, f, key in headline:
        try:
            v = get_path(json.load(open(os.path.join(root, f))), key)
        except Exception as e:
            v = f'not found ({e})'
        report['headline'].append(dict(manuscript=label, file=f, key=key, value=v))
        print(f'   {label:58s} {v if not isinstance(v, float) else round(v, 4)!s:>12}   {f.split("/")[1][:3]} {key}')
    if not a.quick and not a.keep:
        for s in sel:
            for o in (x.lstrip('~') for x in s[4]):
                if os.path.exists(os.path.join(hold, o)):
                    shutil.copy2(os.path.join(hold, o), os.path.join(root, o))
        log('committed result files restored (use --keep to leave the regenerated ones)')
    report['finished'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    bad = [s for s in report['steps'] if s.get('error') or any(v['differences'] for v in s.get('outputs', {}).values())]
    report['summary'] = dict(data_ok=all(r['ok'] for r in report['data']), steps=len(report['steps']), steps_with_differences_or_errors=len(bad),
                             extra=(report.get('extra') or {}).get('same'))
    json.dump(report, open(os.path.join(work, 'reproduce_report.json'), 'w'), indent=1, default=str)
    log('summary', json.dumps(report['summary']))
    return report
