# -*- coding: utf-8 -*-
"""Entry 236: finish the run without a person present, in the order the rule fixes.
1. Wait while the fetch process (pid given) runs; when it ends, count attempted galaxies (spin_run.status's counts, no scores).
2. If any galaxy is untried, restart spin_run.py fetch (resumable), up to 20 times.
3. Then overlap_check.py fetch (amendment 2), then spin_run.py analyse and overlap_check.py analyse, once each.
Log: work/finish.log.  Run from the repository root:  .venv/bin/python -I entries/236-spin-handedness/finish.py PID
"""
import json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
PY = os.path.join(ROOT, '.venv', 'bin', 'python'); LOG = open(os.path.join(HERE, 'work', 'finish.log'), 'a')
log = lambda *a: (LOG.write(time.strftime('%Y-%m-%d %H:%M:%S ') + ' '.join(map(str, a)) + '\n'), LOG.flush())


def alive(pid):
    try:
        os.kill(pid, 0); return True
    except OSError:
        return False


def counts():
    r = subprocess.run([PY, '-I', os.path.join(HERE, 'spin_run.py'), 'status'], cwd=ROOT, capture_output=True, text=True)
    return json.loads(r.stdout.strip().splitlines()[-1])


def run(args, logname):
    with open(os.path.join(HERE, 'work', logname), 'a') as f:
        return subprocess.run([PY, '-I', '-u'] + args, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT).returncode


pid = int(sys.argv[1]); log('watching fetch pid', pid)
while alive(pid):
    time.sleep(600)
for k in range(20):
    c = counts(); log('counts', json.dumps(c))
    if c['attempted'] >= c['sample']:
        break
    log('restarting fetch, attempt', k + 1); run([os.path.join(HERE, 'spin_run.py'), 'fetch'], 'fetch.log')
c = counts()
if c['attempted'] < c['sample']:
    log('stopped: not every galaxy tried after 20 restarts'); sys.exit(1)
log('main run complete; amendment 2 fetch'); run([os.path.join(HERE, 'overlap_check.py'), 'fetch'], 'overlap_fetch.log')
log('analyse (frozen rule, once)'); rc1 = run([os.path.join(HERE, 'spin_run.py'), 'analyse'], 'analyse.log')
rc2 = run([os.path.join(HERE, 'overlap_check.py'), 'analyse'], 'overlap_analyse.log')
log('done', rc1, rc2)
