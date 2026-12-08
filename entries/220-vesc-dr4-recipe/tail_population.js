// Workbench Entry 220, after the ground check (post hoc): who makes the fast tail?  Entry 189's fit (code/vesc_dr4.js, unchanged) with
// fast stars removed by population: hot stars (BP-RP < 0.3), stars near the plane (|b| < 5 deg), both, and both plus ground-refuted.
// Usage: node tail_population.js MAIN_ROWS.json COLOUR.json ({source_id: {bp_rp, b}}) STATUS.json
const fs = require('fs'); const path = require('path');
const V = require(path.join(__dirname, '..', '..', 'code', 'vesc_dr4.js'));
const rows = JSON.parse(fs.readFileSync(process.argv[2], 'utf8')).filter(r => +r.grvs_mag < V.CFG.grvsMax);
const C = JSON.parse(fs.readFileSync(process.argv[3], 'utf8')); const st = JSON.parse(fs.readFileSync(process.argv[4], 'utf8'));
const strip = r => { const o = {}; for (const k of ['n', 'vesc', 'lo', 'hi', 'k', 'k1', 'edge']) o[k] = r[k]; return o; };
const base = V.speeds(rows, V.CFG.sun);
const hot = s => s.v > 350 && C[s.id] && C[s.id].bp_rp !== '' && +C[s.id].bp_rp < 0.3;
const plane = s => s.v > 350 && C[s.id] && Math.abs(+C[s.id].b) < 5;
const ref = s => st[s.id] === 'refuted';
const out = { n_hot: base.filter(hot).length, n_plane: base.filter(plane).length, fits: {} };
out.fits.without_hot = strip(V.fit(base.filter(s => !hot(s))));
out.fits.without_plane = strip(V.fit(base.filter(s => !plane(s))));
out.fits.without_hot_plane = strip(V.fit(base.filter(s => !hot(s) && !plane(s))));
out.fits.without_hot_plane_refuted = strip(V.fit(base.filter(s => !hot(s) && !plane(s) && !ref(s))));
out.fits.without_hot_plane_refuted_within_1p5kpc = strip(V.fit(base.filter(s => !hot(s) && !plane(s) && !ref(s) && s.plx > 0.6667)));
console.log(JSON.stringify(out));
