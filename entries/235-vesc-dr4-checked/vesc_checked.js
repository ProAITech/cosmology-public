// Workbench Entry 235: the Gaia DR4 escape speed with the corrections fixed before the fit (a check on data already seen).
// Rule: Workbench section 235 (id vescchecked), frozen 8 December 2026 before this script's `run` mode was executed.
// Input: Entry 220's rows (data/gaia-dr4-vesc/recipe_rows_{main,plus,minus}.json: parallax minus DPAC's tentative_parallax_bias,
// Entry 189's cuts, Entry 220's velocity cleaning), and three lookups made by Entry 220's checks for the 585 reliable tail stars:
//   tail_colour.json   {source_id: {bp_rp, l, b, ...}}       Gaia DR4 colour and Galactic latitude (tail_population.js)
//   ground_status.json {source_id: confirmed|refuted|unchecked}  DR3 radial velocity within 3 sigma, or a ground survey (APOGEE DR17,
//                      RAVE DR6, GALAH DR3, LAMOST DR7, SDSS-V DR20 BOSS) within 3 sigma and none beyond (ground_check.py)
// Removed (by source_id, from every row file): tail stars that are hot (BP-RP < 0.3), near the plane (|b| < 5 deg), or whose DR4
// velocity is not confirmed (refuted or unchecked).  Stars without a lookup entry (not in the 585) are kept.
// The fit is Entry 189's code (code/vesc_dr4.js), unchanged, through Entry 220's run_fit.js: main fit, Entry 189's six variants,
// 50-refit bootstrap, zero-point shifts of +-0.010 mas, systematic and combined error, V.decide.
// Reported only (not decisive): the tail slope k limited to 2.3-3.7 (Deason et al. 2019's simulation range); stars within 1.5 kpc;
// the same cuts without the confirmation requirement.
// Usage, from the repository root:
//   node entries/235-vesc-dr4-checked/vesc_checked.js counts    (how many stars each cut removes; no fit)
//   node entries/235-vesc-dr4-checked/vesc_checked.js run       (writes entries/235-vesc-dr4-checked/results.json)
const fs = require('fs'); const path = require('path'); const cp = require('child_process'); const crypto = require('crypto');
const ROOT = path.join(__dirname, '..', '..'); const DD = path.join(ROOT, 'data', 'gaia-dr4-vesc');
const WORK = path.join(__dirname, 'work'); fs.mkdirSync(WORK, { recursive: true });
const V = require(path.join(ROOT, 'code', 'vesc_dr4.js'));
const rd = f => JSON.parse(fs.readFileSync(f, 'utf8'));
const sha = f => crypto.createHash('sha256').update(fs.readFileSync(f)).digest('hex');
const C = rd(path.join(DD, 'tail_colour.json')), G = rd(path.join(DD, 'ground_status.json'));
const hot = id => C[id] && C[id].bp_rp !== '' && C[id].bp_rp !== null && +C[id].bp_rp < 0.3;
const plane = id => C[id] && Math.abs(+C[id].b) < 5;
const unconfirmed = id => G[id] !== undefined && G[id] !== 'confirmed';
const drop = { main: id => hot(id) || plane(id) || unconfirmed(id), no_confirm: id => hot(id) || plane(id) };
const files = { main: 'recipe_rows_main.json', plus: 'recipe_rows_plus.json', minus: 'recipe_rows_minus.json' };
function filtered(which, rule) {
  const rows = rd(path.join(DD, files[which])); const keep = rows.filter(r => !drop[rule](String(r.source_id)));
  const out = path.join(WORK, `${rule}_${which}.json`); fs.writeFileSync(out, JSON.stringify(keep)); return { out, n_in: rows.length, n_out: keep.length };
}
const mode = process.argv[2];
const ids = Object.keys(G);
const counts = { tail: ids.length, hot: ids.filter(hot).length, plane: ids.filter(plane).length, unconfirmed: ids.filter(unconfirmed).length,
                 removed_main: ids.filter(drop.main).length, removed_no_confirm: ids.filter(drop.no_confirm).length };
if (mode === 'counts') { console.log(JSON.stringify(counts)); process.exit(0); }
if (mode !== 'run') { console.error('usage: counts | run'); process.exit(1); }
const res = { rule: 'Workbench section 235 (vescchecked), frozen 8 December 2026', counts, inputs: {} };
for (const f of Object.values(files).concat(['tail_colour.json', 'ground_status.json'])) res.inputs['data/gaia-dr4-vesc/' + f] = { bytes: fs.statSync(path.join(DD, f)).size, sha256: sha(path.join(DD, f)) };
const F = {}; for (const w of ['main', 'plus', 'minus']) F[w] = filtered(w, 'main');
const run = cp.spawnSync('node', [path.join(ROOT, 'entries', '220-vesc-dr4-recipe', 'run_fit.js'), F.main.out, F.plus.out, F.minus.out], { encoding: 'utf8', maxBuffer: 1 << 28 });
if (run.status !== 0) { console.error(run.stderr); process.exit(1); }
const main = JSON.parse(run.stdout.trim().split('\n').pop());
res.result = main; res.rows = { main: [F.main.n_in, F.main.n_out], plus: [F.plus.n_in, F.plus.n_out], minus: [F.minus.n_in, F.minus.n_out] };
// reported only
const strip = r => { const o = {}; for (const k of ['n', 'vesc', 'lo', 'hi', 'k', 'k1', 'edge']) o[k] = r[k]; return o; };
const rowsMain = rd(F.main.out).filter(r => +r.grvs_mag < V.CFG.grvsMax); const base = V.speeds(rowsMain, V.CFG.sun);
const rep = {};
rep.within_1p5kpc = strip(V.fit(base.filter(s => s.plx > 0.6667)));
const nc = filtered('main', 'no_confirm'); rep.without_confirmation = strip(V.fit(V.speeds(rd(nc.out).filter(r => +r.grvs_mag < V.CFG.grvsMax), V.CFG.sun)));
const kg = V.CFG.kGrid; V.CFG.kGrid = [2.3, 3.7, 0.1]; rep.k_2p3_3p7 = strip(V.fit(base)); V.CFG.kGrid = kg;
res.reported = rep;
fs.writeFileSync(path.join(__dirname, 'results.json'), JSON.stringify(res, null, 1));
console.log(JSON.stringify({ decision: main.decision, main: strip(main.main), combined: main.combined, reported: rep }));
