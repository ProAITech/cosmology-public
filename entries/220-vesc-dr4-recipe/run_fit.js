// Workbench Entry 220: the fit step.  Runs the committed fitting code of Entry 189 (code/vesc_dr4.js, unchanged) on the rows that
// vesc_recipe.py prepared: parallax already replaced by parallax - tentative_parallax_bias (+ shift), cuts and velocity-quality
// cleaning already applied.  Usage:
//   node entries/220-vesc-dr4-recipe/run_fit.js MAIN.json PLUS.json MINUS.json        (rows for shifts 0, +0.010, -0.010 mas)
// Main: V.runAll (main fit, Entry 189's variants, 50-refit bootstrap).  Zero-point variants: V.fit on their own speeds.
// The systematic is half the range of the best fits of the main fit and every variant that does not reach the grid's edge (Entry
// 189's six and the two zero-point shifts); statistical and systematic errors are combined as in Entry 189, and V.decide decides.
const fs = require('fs'); const path = require('path');
const V = require(path.join(__dirname, '..', '..', 'code', 'vesc_dr4.js'));
const rd = f => JSON.parse(fs.readFileSync(f, 'utf8'));
const log = s => process.stderr.write(s + '\n');
const out = V.runAll(rd(process.argv[2]), log);
const strip = r => { if (r) delete r.profile; return r; };
strip(out.main); for (const k in out.variants) strip(out.variants[k]); if (out.reported) strip(out.reported.grvs_below_13);
const zp = {};
for (const [tag, f] of [['zp_plus_0p010', process.argv[3]], ['zp_minus_0p010', process.argv[4]]]) {
  const rows = rd(f).filter(r => +r.grvs_mag < V.CFG.grvsMax);
  zp[tag] = strip(V.fit(V.speeds(rows, V.CFG.sun))); log(tag + ': ' + JSON.stringify({ n: zp[tag].n, vesc: zp[tag].vesc, lo: zp[tag].lo, hi: zp[tag].hi, k: zp[tag].k, edge: zp[tag].edge }));
}
out.zero_point_variants = zp;
const all = Object.assign({}, out.variants, zp);
const bests = [out.main.vesc].concat(Object.values(all).filter(r => r && !r.edge).map(r => r.vesc));
const sys = 0.5 * (Math.max(...bests) - Math.min(...bests));
const bw = 0.5 * (out.bootstrap.q84 - out.bootstrap.q16);
const sm = Math.max(out.main.vesc - out.main.lo, bw), sp = Math.max(out.main.hi - out.main.vesc, bw);
const lo = Math.hypot(sm, sys), hi = Math.hypot(sp, sys);
out.combined_entry189_variants_only = out.combined;
out.combined = { vesc: out.main.vesc, stat: [sm, sp], sys, tot: [lo, hi], reached_10: Math.max(lo, hi) <= 10 };
out.decision = V.decide(out);
log('decision: ' + out.decision);
console.log(JSON.stringify(out));
