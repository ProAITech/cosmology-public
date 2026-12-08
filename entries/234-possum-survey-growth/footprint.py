# -*- coding: utf-8 -*-
"""Workbench Entry 234, step 0 (positions only): where POSSUM's pipeline polarisation catalogues lie, and how many quasar sight lines
with redshifts they could add to the Faraday-growth test that SPICE-RACS DR2 has not measured.

No POSSUM catalogue is read here (they need a CASDA login); no rotation measure of any survey is read.
  1. CASDA's public TAP service lists the catalogues of project AS203 (POSSUM): file name, quality level, release date, reference
     frequency (https://casda.csiro.au/casda_vo_tools/tap, tables casda.catalogue and casda.project).  The listing is saved as
     casda_as203.csv with the query date.
  2. Each EMU-field file name carries its tile centre (EMU_HHMM+DD, with an A or B half); a tile is taken as a circle of radius
     TILE_R degrees (ASKAP's band-1 footprint is about 30 square degrees).  This is an estimate; the real footprint comes from the
     catalogues' own positions.
  3. Quasars with redshifts (Milliquas v8 type Q, DESI DR1 QSO, Quaia G < 20.5; loaders of Entry 174) inside the footprint at
     |b| >= 20 deg are counted, split by whether a SPICE-RACS DR2 source with a usable RM lies within 10 arcsec (positions from
     Entry 171's cache).

Data: as in entries/174-quaia-replication/README.md (Milliquas, DESI DR1 QSO, Quaia) and entries/171-spice-faraday-redshift/README.md
(SPICE-RACS DR2 cache).
Run: .venv/bin/python -I entries/234-possum-survey-growth/footprint.py
"""
import csv, datetime, io, json, os, re, sys, urllib.parse, urllib.request
import numpy as np
import healpy as hp
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '174-quaia-replication'))
import quaia_growth as q   # noqa: E402

TAP = 'https://casda.csiro.au/casda_vo_tools/tap/sync'
QUERY = ("SELECT c.filename, c.quality_level, c.released_date, c.freq_ref FROM casda.catalogue c "
         "JOIN casda.project p ON c.project_id = p.id WHERE p.opal_code = 'AS203'")
TILE_R, NSIDE, BCUT, MATCH = 3.1, 128, 20.0, 10.0


def listing():
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=QUERY)).encode()
    req = urllib.request.Request(TAP, data=data, headers={'User-Agent': 'research-client'})
    txt = urllib.request.urlopen(req, timeout=300).read().decode()
    open(os.path.join(HERE, 'casda_as203.csv'), 'w').write(txt)
    return list(csv.DictReader(io.StringIO(txt)))


def tile_centre(name):
    m = re.match(r'EMU_(\d\d)(\d\d)([+-])(\d\d)', name)
    ra = (int(m.group(1)) + int(m.group(2)) / 60) * 15; dec = int(m.group(4)) * (1 if m.group(3) == '+' else -1)
    return ra, dec


def main():
    rows = listing()
    emu = [r for r in rows if '.i.EMU_' in r['filename'] and r['quality_level'] != 'BAD']
    tiles = sorted(set(re.search(r'\.i\.(EMU_\d{4}[+-]\d\d)', r['filename']).group(1) for r in emu))
    cen = np.array([tile_centre(t) for t in tiles])
    cover = np.zeros(hp.nside2npix(NSIDE), bool)
    for ra, dec in cen:
        cover[hp.query_disc(NSIDE, hp.ang2vec(ra, dec, lonlat=True), np.radians(TILE_R))] = True
    th, ph = hp.pix2ang(NSIDE, np.arange(cover.size)); ra_p, dec_p = np.degrees(ph), 90 - np.degrees(th)
    l_p, b_p = q.galactic(ra_p, dec_p)
    hi = np.abs(b_p) >= BCUT
    pixarea = hp.nside2pixarea(NSIDE, degrees=True)
    z = np.load(os.path.join(ROOT, 'entries', '171-spice-faraday-redshift', 'work', 'spice_rm.npz'))
    stree = cKDTree(q.unit(z['ra'], z['dec']))               # positions only
    out = dict(date=datetime.date.today().isoformat(), tap_query=QUERY, n_catalogues_AS203=len(rows),
               n_emu_catalogues_not_bad=len(emu), n_emu_tiles=len(tiles), tile_radius_deg=TILE_R,
               quality_emu={k: sum(r['quality_level'] == k for r in emu) for k in ('GOOD', 'UNCERTAIN')},
               area_deg2=float(cover.sum() * pixarea), area_abs_b_ge_20_deg2=float((cover & hi).sum() * pixarea),
               dec_range=[float(cen[:, 1].min()), float(cen[:, 1].max())], catalogues={})
    mq = q.load_milliquas(); isQ = mq['cls'] == 'Q'
    cats = dict(milliquas_Q={k: v[isQ] for k, v in mq.items()}, desi_dr1_qso=q.load_desi(), quaia_G205=q.load_quaia()[0])
    seen = None
    for name, c in cats.items():
        ok = np.isfinite(c['z']) & (c['z'] > 0)
        ra, dec = c['ra'][ok], c['dec'][ok]
        pix = hp.ang2pix(NSIDE, ra, dec, lonlat=True)
        _, b = q.galactic(ra, dec)
        inside = cover[pix] & (np.abs(b) >= BCUT)
        d, _ = stree.query(q.unit(ra[inside], dec[inside]))
        on_spice = d < q.chord(MATCH / 3600)
        out['catalogues'][name] = dict(in_footprint=int(inside.sum()), within_10arcsec_of_spice=int(on_spice.sum()),
                                       not_on_spice=int((~on_spice).sum()))
        u = q.unit(ra[inside][~on_spice], dec[inside][~on_spice])
        seen = u if seen is None else np.vstack([seen, u[cKDTree(seen).query(u)[0] > q.chord(2 / 3600)]])
    out['distinct_quasars_not_on_spice'] = int(len(seen))
    json.dump(out, open(os.path.join(HERE, 'footprint.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
