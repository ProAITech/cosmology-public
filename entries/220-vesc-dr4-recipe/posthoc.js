// Workbench Entry 220, post hoc (after the frozen result): why does the DR4 tail still push k to the grid's edge?
// Usage: node entries/220-vesc-dr4-recipe/posthoc.js MAIN_ROWS.json DR3RV.json
// Fits with Entry 189's code (code/vesc_dr4.js) under changed settings, one at a time:
//   outlier floor 1%, 2%, 5% (frozen 0.2%); tail slope k limited to 2.3-3.7 (the range Deason et al. 2019 took from simulations);
//   only stars whose DR4 velocity is confirmed by a DR3 velocity within 3 sigma (DR3RV.json: {source_id: [rv3, err3]});
//   and those within 1.5 kpc.  Also the fastest stars (v > 500 km/s) with their speed, error, parallax and velocity data.
const fs = require('fs'); const path = require('path');
const V = require(path.join(__dirname, '..', '..', 'code', 'vesc_dr4.js'));
const rows = JSON.parse(fs.readFileSync(process.argv[2], 'utf8')).filter(r => +r.grvs_mag < V.CFG.grvsMax);
const rv3 = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
const strip = r => { const o = {}; for (const k of ['n', 'vesc', 'lo', 'hi', 'k', 'k1', 'edge']) o[k] = r[k]; return o; };
const base = V.speeds(rows, V.CFG.sun);
const out = { n_reliable: rows.length, fits: {} };
const save = { outlier: V.CFG.outlier, kGrid: V.CFG.kGrid.slice() };
for (const f of [0.01, 0.02, 0.05]) { V.CFG.outlier = f; out.fits['outlier_' + f] = strip(V.fit(base)); process.stderr.write('outlier ' + f + ' ' + JSON.stringify(out.fits['outlier_' + f]) + '\n'); }
V.CFG.outlier = save.outlier;
V.CFG.kGrid = [2.3, 3.7, 0.1]; out.fits.k_2p3_3p7 = strip(V.fit(base)); process.stderr.write('k 2.3-3.7 ' + JSON.stringify(out.fits.k_2p3_3p7) + '\n');
out.fits.k_2p3_3p7_within_1p5kpc = strip(V.fit(base.filter(s => s.plx > 0.6667)));
V.CFG.kGrid = save.kGrid;
const idx = {}; rows.forEach((r, i) => idx[r.source_id] = r);
const confirmed = base.filter(s => { const r = idx[s.id], d = rv3[s.id]; if (!d) return false;
  return Math.abs(+r.radial_velocity - d[0]) < 3 * Math.hypot(+r.radial_velocity_error, d[1]); });
out.n_confirmed = confirmed.length; out.n_with_dr3_rv = base.filter(s => rv3[s.id]).length;
out.fits.dr3_confirmed_rv = strip(V.fit(confirmed)); out.fits.dr3_confirmed_rv_within_1p5kpc = strip(V.fit(confirmed.filter(s => s.plx > 0.6667)));
process.stderr.write('confirmed ' + JSON.stringify(out.fits.dr3_confirmed_rv) + '\n');
out.fastest = base.filter(s => s.v > 500).sort((a, b) => b.v - a.v).map(s => { const r = idx[s.id], d = rv3[s.id];
  return { id: s.id, v: +s.v.toFixed(1), e: +s.e.toFixed(1), plx: +(+r.parallax).toFixed(4), plx_err: +(+r.parallax_error).toFixed(4),
           rv: +(+r.radial_velocity).toFixed(1), rv_err: +(+r.radial_velocity_error).toFixed(2), rv_nb: +r.rv_nb_transits, grvs: +(+r.grvs_mag).toFixed(2),
           ruwe: +(+r.ruwe).toFixed(2), rv_dr3: d ? d[0] : null, rv_dr3_err: d ? d[1] : null }; });
out.n_above = { 450: base.filter(s => s.v > 450).length, 500: base.filter(s => s.v > 500).length, 550: base.filter(s => s.v > 550).length, 600: base.filter(s => s.v > 600).length };
console.log(JSON.stringify(out));
