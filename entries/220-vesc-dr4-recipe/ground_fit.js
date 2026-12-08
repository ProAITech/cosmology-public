// Workbench Entry 220, ground check: Entry 189's fit (code/vesc_dr4.js, unchanged) on the main sample with refuted fast stars removed,
// and on fast stars confirmed by DR3 or the ground only.  Usage: node ground_fit.js MAIN_ROWS.json STATUS.json ({id: confirmed|refuted|unchecked})
const fs = require('fs'); const path = require('path');
const V = require(path.join(__dirname, '..', '..', 'code', 'vesc_dr4.js'));
const rows = JSON.parse(fs.readFileSync(process.argv[2], 'utf8')).filter(r => +r.grvs_mag < V.CFG.grvsMax);
const st = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
const strip = r => { const o = {}; for (const k of ['n', 'vesc', 'lo', 'hi', 'k', 'k1', 'edge']) o[k] = r[k]; return o; };
const base = V.speeds(rows, V.CFG.sun);
const out = {};
out.main_without_refuted = strip(V.fit(base.filter(s => st[s.id] !== 'refuted')));
out.confirmed_only = strip(V.fit(base.filter(s => s.v <= 350 || st[s.id] === 'confirmed')));
out.confirmed_only_within_1p5kpc = strip(V.fit(base.filter(s => (s.v <= 350 || st[s.id] === 'confirmed') && s.plx > 0.6667)));
console.log(JSON.stringify(out));
