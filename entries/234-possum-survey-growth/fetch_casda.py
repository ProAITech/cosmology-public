# -*- coding: utf-8 -*-
"""Workbench Entry 234: fetch the POSSUM pipeline polarisation catalogues (CASDA project AS203) that the frozen rule names.

Source: CSIRO ASKAP Science Data Archive, https://data.csiro.au/domain/casdaObservation (CC BY 4.0).  The user signs in there, selects
the files (at most 100 at a time: 240 gives error 400, 540 gives error 414) and requests a web download; CASDA answers with a request
page that holds temporary links and one checksum file per catalogue.  This script reads such pages, accepts only file names that are in
casda_as203.csv with an EMU field and quality GOOD or UNCERTAIN (the rule's 540), downloads what is missing, checks each file
against the MD5 sum CASDA gives for it, and writes manifest.json (name, bytes, md5, sha256).  No catalogue value is read.

Run from the repository root:
  .venv/bin/python -I entries/234-possum-survey-growth/fetch_casda.py fetch PAGE_URL [PAGE_URL ...]
  .venv/bin/python -I entries/234-possum-survey-growth/fetch_casda.py status
The page addresses expire after three days and are not recorded here.
"""
import csv, hashlib, html, json, os, re, sys, time, urllib.error, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DATA = os.path.join(ROOT, 'data', 'possum-casda-as203'); MAN = os.path.join(HERE, 'manifest.json')
HOSTS = ('ingest.pawsey.org.au', 'casda.csiro.au')


def wanted():
    return {r['filename'] for r in csv.DictReader(open(os.path.join(HERE, 'casda_as203.csv')))
            if '.i.EMU_' in r['filename'] and r['quality_level'] in ('GOOD', 'UNCERTAIN')}


def get(url, tries=5):
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'python-urllib'}), timeout=180) as r:
                return r.read()
        except Exception as err:
            if k == tries - 1 or getattr(err, 'code', None) == 404:
                raise
            time.sleep(3 * 2 ** k)


def links(page_url):
    """{file name: (link, checksum link)} over every page of one request"""
    base = re.sub(r'/page/\d+.*$', '', page_url); out, sums, k = {}, {}, 1
    while True:
        try:
            t = get(base + '/page/%d' % k).decode('utf-8', 'replace'); new = 0
        except urllib.error.HTTPError as err:          # one past the last page
            if err.code == 404 and k > 1:
                break
            raise
        for h in re.findall(r'href="([^"]+)"', t):
            u = urllib.parse.urljoin(base, html.unescape(h)); p = urllib.parse.urlparse(u)
            if p.scheme != 'https' or p.hostname not in HOSTS:
                continue
            n = os.path.basename(urllib.parse.unquote(p.path))
            if n.endswith('.polarisation.xml') and n not in out:
                out[n] = u; new += 1
            elif n.endswith('.polarisation.xml.checksum'):
                sums[n[:-9]] = u
        if not new:
            break
        k += 1
    return {n: (u, sums.get(n)) for n, u in out.items()}


def one(job):
    n, u, s = job; path = os.path.join(DATA, n)
    want = get(s).decode('ascii', 'replace').strip().lower() if s else ''        # CASDA gives the MD5 sum, 32 hexadecimal digits
    for _ in range(3):
        b = get(u); md5 = hashlib.md5(b).hexdigest(); ok = md5 == want
        if ok:
            break
    if not ok:
        return n, None, 'checksum differs or is missing: ' + want[:64]
    with open(path + '.part', 'wb') as f:
        f.write(b)
    os.replace(path + '.part', path)
    return n, dict(bytes=len(b), md5=md5, sha256=hashlib.sha256(b).hexdigest()), ''


def fetch(pages):
    os.makedirs(DATA, exist_ok=True); W = wanted(); man = json.load(open(MAN)) if os.path.exists(MAN) else {}
    jobs, other = [], 0
    for p in pages:
        L = links(p); print('request page: %d catalogues' % len(L), flush=True)
        for n, (u, s) in L.items():
            if n not in W:
                other += 1
            elif n not in man or not os.path.exists(os.path.join(DATA, n)):
                jobs.append((n, u, s))
    print('to fetch %d; not in the rule %d' % (len(jobs), other), flush=True)
    t0 = time.time(); done = 0
    with ThreadPoolExecutor(6) as ex:
        for n, m, err in ex.map(one, jobs):
            if m:
                man[n] = m; done += 1
            else:
                print('FAILED', n, err, flush=True)
            if done % 20 == 0:
                json.dump(man, open(MAN, 'w'), indent=0, sort_keys=True); print('%d done, %.0f s' % (done, time.time() - t0), flush=True)
    json.dump(man, open(MAN, 'w'), indent=0, sort_keys=True); status()


def status():
    W = wanted(); man = json.load(open(MAN)) if os.path.exists(MAN) else {}
    have = [n for n in W if n in man and os.path.exists(os.path.join(DATA, n)) and os.path.getsize(os.path.join(DATA, n)) == man[n]['bytes']]
    print('%d of %d on disk, each matching the MD5 sum from CASDA, %.2f GB' % (len(have), len(W), sum(man[n]['bytes'] for n in have) / 1e9))


if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == 'fetch':
        fetch(sys.argv[2:])
    elif sys.argv[1:] == ['status']:
        status()
    else:
        sys.exit(__doc__)
