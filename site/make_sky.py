#!/usr/bin/env python3
"""Make site/assets/sky.bin, the sky drawn on the website's front page, from the inquiry's rotation-measure table.

Source: SPICE-RACS DR2 (Thomson et al. 2026), data/spice-racs-dr2/spice-racs.dr2.fits.gz, https://data.csiro.au/collection/csiro:64891,
4,968,301,262 bytes, sha256 a1a2f3c1...; the usable rows as Entry 171 cut them (entries/171-spice-faraday-redshift/work/spice_rm.npz,
333,174 rows: ra, dec, rm, rm_err).  Written: 90,000 of them drawn at random (seed 1), so the map keeps the survey's own density.
Format: N records of 5 bytes: RA as uint16 (0-65535 = 0-360 deg), sin(Dec) as uint16 (0-65535 = -1..1), little-endian, then
RM as int8 = round(127 tanh(RM / 60 rad m^-2)).  Positive RM: the field along the line of sight points towards us on balance.
Run from the repository root:  .venv/bin/python -I site/make_sky.py
"""
import numpy as np
d = np.load('entries/171-spice-faraday-redshift/work/spice_rm.npz'); n = len(d['ra'])
i = np.sort(np.random.default_rng(1).choice(n, 90000, replace=False)); np.random.default_rng(2).shuffle(i)
out = np.zeros(len(i), dtype=[('a', '<u2'), ('s', '<u2'), ('r', 'i1')])
out['a'] = np.round(np.mod(d['ra'][i], 360) / 360 * 65535); out['s'] = np.round((np.sin(np.radians(d['dec'][i])) + 1) / 2 * 65535)
out['r'] = np.round(127 * np.tanh(d['rm'][i] / 60)); out.tofile('site/assets/sky.bin')
print(n, len(out), out.nbytes, 'share positive %.3f' % (d['rm'][i] > 0).mean(), 'median |RM| %.1f' % np.median(np.abs(d['rm'][i])), 'Dec %.1f to %.1f' % (d['dec'].min(), d['dec'].max()))
