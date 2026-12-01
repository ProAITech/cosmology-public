// Entry 189: the Milky Way's escape speed at the Sun from Gaia DR4, by the rule frozen in Workbench section 189 before DR4's release.
//
// Entry 151 measured 515 (+22, -18) km/s from Gaia DR3 (code/gaia_vesc.js holds its query; its fitting code was run in the browser
// and not saved, so this file writes the whole method down before DR4 exists).  The halo of Entry 103 predicts 482 km/s to twice its
// radius (511 to infinity); MOND at the external field of Entry 108 predicts 519 km/s.
//
// Where it runs.  The ESA archive blocks other origins, so the query part runs in a browser tab on https://gea.esac.esa.int/archive/.
// The fitting part is plain JavaScript and also runs in Node, which is how it was rehearsed (node code/vesc_dr4.js rehearse).
//
// On DR4 day, in the console of a gea.esac.esa.int tab, after pasting this file:
//   const V = window.__vescDR4;
//   const sc = await V.checkSchema();           // lists missing columns; the substitutions it implies are reported with the result
//   const rows = await V.query();               // one asynchronous ADQL job; returns the stars with v_gc > 300 km/s
//   const R = V.runAll(rows);                   // main fit, the variants, systematics and the decision
//
// The rule (section 189 has the full text):
//   Stars     gaiadr4.gaia_source: parallax_over_error > 20, ruwe < 1.4, a radial velocity, parallax > 0.333 mas (within 3 kpc),
//             Galactocentric speed > 300 km/s computed in the query; reliable velocities: grvs_mag < 12 (as Entry 151).
//   Speeds    Sun's velocity (12.9, 245.6, 7.78) km/s; ICRS -> Galactic rotation T; each speed's error from 60 Monte Carlo draws of
//             parallax, proper motions and radial velocity (independent Gaussians, as Entry 151); speed at the catalogue values.
//   Model     Leonard & Tremaine tail P(v) = (k+1)(vesc - v)^k / (vesc - vmin)^(k+1) on vmin < v < vesc, vmin = 350 km/s,
//             convolved with each star's Gaussian speed error and normalised over the observed range v > vmin; plus a 0.2% outlier
//             floor uniform on 350-900 km/s.  Grid vesc 440-740 (step 2), k 0.6-7.0 (step 0.1), flat in both.
//   Errors    statistical, on each side: the larger of the profile-likelihood half-width (lnL falls by 0.5, maximised over k) and the
//             half the 16th-84th percentile range of 50 parametric-bootstrap refits (the profile interval alone is too narrow);
//             systematic = half the range of the best fits of the main fit and six variants (vmin 375; Sun's rotation 238 and
//             252 km/s; within 1.5 kpc; speed error below 10 km/s; radial-velocity variables removed); combined in quadrature.
//   Also run  the same code on gaiadr3.gaia_source (V.query(null, 'gaiadr3.gaia_source')), reported beside Entry 151's 515 km/s.
//   Decision  fewer than 300 stars above vmin: not tested.  z_h = (v - 482)/sigma and z_m = (v - 519)/sigma, sigma on the side
//             facing each prediction.  z_h >= 3 and |z_m| < 2: the halo of Entry 103 is excluded, MOND (or a heavier halo) agrees.
//             z_m <= -3 and |z_h| < 2: MOND at its external field is excluded, the halo agrees.  Both within 2: undecided.  Both
//             3 or more away: neither reading.  Otherwise unresolved.  Whether the total error reaches +-10 km/s is reported.

(function (root) {
  const T = [[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132], [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
             [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669]];
  const CFG = {
    table: 'gaiadr4.gaia_source', poe: 20, ruwe: 1.4, plxMin: 0.333, vQuery: 300, grvsMax: 12, vmin: 350, vmaxOut: 900, outlier: 0.002,
    vescGrid: [440, 740, 2], kGrid: [0.6, 7.0, 0.1], nmc: 60, seed: 20261189, sun: [12.9, 245.6, 7.78], minStars: 300, nboot: 50,
    pred: { halo_2R200: 482, halo_inf: 511, mond: 519 },
    cols: ['source_id', 'ra', 'dec', 'parallax', 'parallax_error', 'pmra', 'pmra_error', 'pmdec', 'pmdec_error', 'radial_velocity',
           'radial_velocity_error', 'grvs_mag', 'phot_g_mean_mag', 'ruwe', 'rv_chisq_pvalue', 'rv_renormalised_gof'],
    required: ['source_id', 'ra', 'dec', 'parallax', 'parallax_error', 'pmra', 'pmra_error', 'pmdec', 'pmdec_error', 'radial_velocity',
               'radial_velocity_error', 'grvs_mag', 'ruwe', 'parallax_over_error'],
  };

  // ---------------------------------------------------------------- random numbers (seeded, so every run gives the same errors)
  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  function gauss(rnd) { let u = 0, v = 0; while (u === 0) u = rnd(); while (v === 0) v = rnd();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }

  // ---------------------------------------------------------------- speeds
  function vgc(ra, dec, plx, pmra, pmdec, rv, sun) {
    const a = ra * Math.PI / 180, d = dec * Math.PI / 180, va = 4.74047 * pmra / plx, vd = 4.74047 * pmdec / plx;
    const ex = rv * Math.cos(d) * Math.cos(a) - va * Math.sin(a) - vd * Math.sin(d) * Math.cos(a);
    const ey = rv * Math.cos(d) * Math.sin(a) + va * Math.cos(a) - vd * Math.sin(d) * Math.sin(a);
    const ez = rv * Math.sin(d) + vd * Math.cos(d);
    let s = 0; for (let i = 0; i < 3; i++) { const g = T[i][0] * ex + T[i][1] * ey + T[i][2] * ez + sun[i]; s += g * g; }
    return Math.sqrt(s);
  }
  function speeds(rows, sun) {
    const rnd = mulberry32(CFG.seed);
    return rows.map(r => {
      const x = k => +r[k];
      const v = vgc(x('ra'), x('dec'), x('parallax'), x('pmra'), x('pmdec'), x('radial_velocity'), sun);
      let m = 0, m2 = 0;
      for (let j = 0; j < CFG.nmc; j++) {
        const p = x('parallax') + x('parallax_error') * gauss(rnd);
        const w = vgc(x('ra'), x('dec'), p > 0 ? p : 1e-3, x('pmra') + x('pmra_error') * gauss(rnd), x('pmdec') + x('pmdec_error') * gauss(rnd),
                      x('radial_velocity') + x('radial_velocity_error') * gauss(rnd), sun);
        m += w; m2 += w * w;
      }
      m /= CFG.nmc; const sd = Math.sqrt(Math.max(0, m2 / CFG.nmc - m * m) * CFG.nmc / (CFG.nmc - 1));
      return { id: r.source_id, v, e: sd, plx: x('parallax'), grvs: x('grvs_mag'), pval: r.rv_chisq_pvalue === undefined || r.rv_chisq_pvalue === '' ? NaN : x('rv_chisq_pvalue'),
               gof: r.rv_renormalised_gof === undefined || r.rv_renormalised_gof === '' ? NaN : x('rv_renormalised_gof') };
    });
  }

  // ---------------------------------------------------------------- the fit
  const erf = x => { const t = 1 / (1 + 0.3275911 * Math.abs(x)); const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
    return x >= 0 ? y : -y; };
  const Phi = x => 0.5 * (1 + erf(x / Math.SQRT2));
  function grid(a) { const out = []; for (let x = a[0]; x <= a[1] + 1e-9; x += a[2]) out.push(Math.round(x * 1000) / 1000); return out; }

  // lnL(vesc, k) for stars {v, e} with v > vmin.  The model density on a 1 km/s grid of true speeds u (vmin..vesc) is convolved with
  // each star's Gaussian error; the normalisation integrates the convolved density over observed v > vmin.  Stars are grouped by
  // error (rounded to 0.5 km/s) for the normalisation.
  function fit(stars, vmin) {
    vmin = vmin === undefined ? CFG.vmin : vmin;
    const S = stars.filter(s => s.v > vmin && isFinite(s.v) && isFinite(s.e) && s.e > 0);
    const VE = grid(CFG.vescGrid), K = grid(CFG.kGrid);
    const fl = CFG.outlier / (CFG.vmaxOut - vmin);
    const eg = {}; S.forEach(s => { const q = Math.max(0.5, Math.round(s.e * 2) / 2); s.eq = q; eg[q] = (eg[q] || 0) + 1; });
    const L = VE.map(() => K.map(() => 0));
    for (let a = 0; a < VE.length; a++) {
      const ve = VE[a], n = Math.floor(ve - vmin);
      if (n < 2) { for (let b = 0; b < K.length; b++) L[a][b] = -Infinity; continue; }
      const u = []; for (let j = 0; j < n; j++) u.push(vmin + j + 0.5);
      for (let b = 0; b < K.length; b++) {
        const k = K[b], D = ve - vmin, P = u.map(x => (k + 1) * Math.pow(ve - x, k) / Math.pow(D, k + 1));   // density per km/s, sums to ~1
        const Z = {}; for (const q in eg) { let z = 0; for (let j = 0; j < n; j++) z += P[j] * Phi((u[j] - vmin) / q); Z[q] = z; }
        let ll = 0;
        for (const s of S) {
          const lo = Math.max(0, Math.floor(s.v - 6 * s.e - vmin)), hi = Math.min(n - 1, Math.ceil(s.v + 6 * s.e - vmin));
          let c = 0; for (let j = lo; j <= hi; j++) { const t = (s.v - u[j]) / s.e; c += P[j] * Math.exp(-0.5 * t * t); }
          c /= s.e * Math.sqrt(2 * Math.PI);
          ll += Math.log((1 - CFG.outlier) * c / Z[s.eq] + fl);
        }
        L[a][b] = ll;
      }
    }
    // profile over k
    const prof = VE.map((ve, a) => { let m = -Infinity, kb = null; K.forEach((k, b) => { if (L[a][b] > m) { m = L[a][b]; kb = k; } }); return { ve, ll: m, k: kb }; });
    let best = prof[0]; prof.forEach(p => { if (p.ll > best.ll) best = p; });
    const inside = prof.filter(p => p.ll >= best.ll - 0.5).map(p => p.ve);
    let kbest = null, kmax = -Infinity; const kprof = K.map((k, b) => { let m = -Infinity; VE.forEach((ve, a) => { if (L[a][b] > m) m = L[a][b]; }); if (m > kmax) { kmax = m; kbest = k; } return { k, ll: m }; });
    const kin = kprof.filter(p => p.ll >= kmax - 0.5).map(p => p.k);
    const dll = ve => { const p = prof.find(q => q.ve === ve); return p ? p.ll - best.ll : null; };
    return { n: S.length, vesc: best.ve, k: best.k, lo: Math.min(...inside), hi: Math.max(...inside), k1: [Math.min(...kin), Math.max(...kin)],
             edge: best.ve === VE[0] || best.ve === VE[VE.length - 1] || best.k === K[0] || best.k === K[K.length - 1],
             d482: dll(482), d519: dll(518) === null ? null : 0.5 * (dll(518) + dll(520)), profile: prof.map(p => [p.ve, Math.round((p.ll - best.ll) * 100) / 100]) };
  }

  // ---------------------------------------------------------------- the variants, systematics and the decision
  function runAll(rows, log) {
    log = log || (s => console.log(s));
    const reliable = rows.filter(r => +r.grvs_mag < CFG.grvsMax);
    const base = speeds(reliable, CFG.sun);
    const out = { counts: { queried: rows.length, reliable: reliable.length, above350: base.filter(s => s.v > 350).length,
                            above450: base.filter(s => s.v > 450).length } };
    out.main = fit(base); log('main: ' + JSON.stringify({ n: out.main.n, vesc: out.main.vesc, lo: out.main.lo, hi: out.main.hi, k: out.main.k }));
    const varDefs = {
      vmin_375: () => fit(base, 375),
      sun_238: () => fit(speeds(reliable, [12.9, 238.0, 7.78])),
      sun_252: () => fit(speeds(reliable, [12.9, 252.0, 7.78])),
      within_1p5kpc: () => fit(base.filter(s => s.plx > 0.6667)),
      err_below_10: () => fit(base.filter(s => s.e < 10)),
      no_rv_variables: () => { const hasCols = base.some(s => isFinite(s.pval)); if (!hasCols) return null;
        return fit(base.filter(s => !(isFinite(s.pval) && isFinite(s.gof) && s.pval <= 0.01 && s.gof > 4))); },
    };
    out.variants = {};
    for (const k in varDefs) { const r = varDefs[k](); out.variants[k] = r; if (r) log(k + ': ' + JSON.stringify({ n: r.n, vesc: r.vesc, lo: r.lo, hi: r.hi, k: r.k, edge: r.edge })); }
    const bests = [out.main.vesc].concat(Object.values(out.variants).filter(r => r && !r.edge).map(r => r.vesc));
    const sys = 0.5 * (Math.max(...bests) - Math.min(...bests));
    out.bootstrap = bootstrap(base.filter(s => s.v > CFG.vmin), out.main, CFG.nboot);
    log('bootstrap: ' + JSON.stringify({ sd: out.bootstrap.sd, mean: out.bootstrap.mean, q16: out.bootstrap.q16, q84: out.bootstrap.q84 }));
    const bw = 0.5 * (out.bootstrap.q84 - out.bootstrap.q16);
    const sm = Math.max(out.main.vesc - out.main.lo, bw), sp = Math.max(out.main.hi - out.main.vesc, bw);
    const lo = Math.hypot(sm, sys), hi = Math.hypot(sp, sys);
    out.combined = { vesc: out.main.vesc, stat: [sm, sp], sys, tot: [lo, hi], reached_10: Math.max(lo, hi) <= 10 };
    out.decision = decide(out);
    log('decision: ' + out.decision);
    // reported only: the fainter velocities (grvs_mag < 13), and the halo's escape to infinity
    const faint = rows.filter(r => +r.grvs_mag < 13);
    out.reported = { grvs_below_13: faint.length > reliable.length ? fit(speeds(faint, CFG.sun)) : null,
                     above475: base.filter(s => s.v > 475).length, k_interval: out.main.k1 };
    return out;
  }
  // Parametric bootstrap of the main fit: B samples of the same size, true speeds drawn from the best-fit tail, each given an error
  // resampled from the stars' own errors and kept if observed above vmin; each refitted.  The rehearsal found the profile interval
  // too narrow by a factor of about 1.5-2 (the fits wander along the k-vesc ridge), so the statistical error on each side is the
  // larger of the profile half-width and half the bootstrap's 16th-84th percentile range (robust to the long upper tail of refits).
  function bootstrap(stars, f, B) {
    const errs = stars.map(s => s.e), out = [];
    for (let b = 0; b < B; b++) {
      const r = mulberry32(CFG.seed + 7919 * (b + 1)), sim = [];
      while (sim.length < f.n) { const e = errs[Math.floor(r() * errs.length)];
        const vt = f.vesc - (f.vesc - CFG.vmin) * Math.pow(r(), 1 / (f.k + 1)); const v = vt + e * gauss(r); if (v > CFG.vmin) sim.push({ v, e }); }
      out.push(fit(sim).vesc);
    }
    out.sort((a, b) => a - b);
    const m = out.reduce((a, x) => a + x, 0) / B, sd = Math.sqrt(out.reduce((a, x) => a + (x - m) * (x - m), 0) / (B - 1));
    const q = p => out[Math.min(B - 1, Math.floor(p * B))];
    return { B, sd, mean: m, bias: m - f.vesc, q16: q(0.16), q84: q(0.84), fits: out };
  }
  function decide(out) {
    if (out.main.n < CFG.minStars) return 'not tested (fewer than ' + CFG.minStars + ' stars above 350 km/s)';
    if (out.main.edge) return 'unresolved (the main fit runs to the edge of the grid)';
    const v = out.combined.vesc, [lo, hi] = out.combined.tot;
    const zh = (v - CFG.pred.halo_2R200) / (v >= CFG.pred.halo_2R200 ? lo : hi);
    const zm = (v - CFG.pred.mond) / (v >= CFG.pred.mond ? lo : hi);
    out.combined.z = { halo_2R200: zh, mond: zm, halo_inf: (v - CFG.pred.halo_inf) / (v >= CFG.pred.halo_inf ? lo : hi) };
    if (zh >= 3 && Math.abs(zm) < 2) return 'the halo of Entry 103 is excluded (482 km/s at ' + zh.toFixed(1) + ' sigma); MOND at its external field, or a heavier halo, agrees';
    if (zm <= -3 && Math.abs(zh) < 2) return 'MOND at its external field is excluded (519 km/s at ' + (-zm).toFixed(1) + ' sigma); the halo of Entry 103 agrees';
    if (Math.abs(zh) < 2 && Math.abs(zm) < 2) return 'undecided (both readings within 2 sigma)';
    if (Math.abs(zh) >= 3 && Math.abs(zm) >= 3) return 'neither reading (both 3 sigma or more away)';
    return 'unresolved';
  }

  // ---------------------------------------------------------------- the archive (browser only)
  async function tap(adql) {
    const fd = new URLSearchParams({ REQUEST: 'doQuery', LANG: 'ADQL', FORMAT: 'csv', PHASE: 'RUN', QUERY: adql });
    const r = await fetch('/tap-server/tap/async', { method: 'POST', body: fd, redirect: 'follow' });
    const job = r.url.replace(/\/$/, '');
    for (let i = 0; i < 900; i++) { const ph = (await (await fetch(job + '/phase')).text()).trim();
      if (ph === 'COMPLETED') break; if (ph === 'ERROR' || ph === 'ABORTED') throw new Error('TAP ' + ph + ': ' + (await (await fetch(job + '/error')).text()).slice(0, 300));
      await new Promise(z => setTimeout(z, 2000)); }
    const csv = await (await fetch(job + '/results/result')).text(), L = csv.trim().split('\n'), H = L[0].split(',');
    return L.slice(1).map(l => { const v = l.split(','), o = {}; H.forEach((h, i) => o[h] = v[i]); return o; });
  }
  async function checkSchema() {
    const rows = await tap("SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name = '" + CFG.table + "'");
    const have = new Set(rows.map(r => r.column_name));
    return { table: CFG.table, ncols: have.size, missing_required: CFG.required.filter(c => !have.has(c)), missing_optional: CFG.cols.filter(c => !have.has(c) && !CFG.required.includes(c)) };
  }
  function adqlVgc2(sun) {
    const a = 'RADIANS(ra)', d = 'RADIANS(dec)', vr = 'radial_velocity', va = '(4.74047*pmra/parallax)', vd = '(4.74047*pmdec/parallax)';
    const ex = `(${vr}*COS(${d})*COS(${a}) - ${va}*SIN(${a}) - ${vd}*SIN(${d})*COS(${a}))`, ey = `(${vr}*COS(${d})*SIN(${a}) + ${va}*COS(${a}) - ${vd}*SIN(${d})*SIN(${a}))`, ez = `(${vr}*SIN(${d}) + ${vd}*COS(${d}))`;
    const g = [0, 1, 2].map(i => `(${T[i][0]}*${ex} + ${T[i][1]}*${ey} + ${T[i][2]}*${ez} + ${sun[i]})`);
    return `(POWER(${g[0]},2)+POWER(${g[1]},2)+POWER(${g[2]},2))`;
  }
  async function query(cols, table) {
    cols = cols || CFG.cols; table = table || CFG.table;           // table 'gaiadr3.gaia_source' repeats Entry 151 with this code
    const q = `SELECT ${cols.join(', ')} FROM ${table} WHERE parallax_over_error > ${CFG.poe} AND ruwe < ${CFG.ruwe} AND radial_velocity IS NOT NULL ` +
              `AND parallax > ${CFG.plxMin} AND ${adqlVgc2(CFG.sun)} > ${CFG.vQuery * CFG.vQuery}`;
    return tap(q);
  }

  // ---------------------------------------------------------------- rehearsal (Node): Entry 151's histogram, and synthetic tails
  function drawTail(n, ve, k, vmin, rnd, emed) {
    const out = []; for (let i = 0; i < n; i++) { const vt = ve - (ve - vmin) * Math.pow(rnd(), 1 / (k + 1));
      const e = emed * Math.exp(0.5 * gauss(rnd)); out.push({ v: vt + e * gauss(rnd), e }); } return out.filter(s => s.v > vmin);
  }
  function rehearse() {
    const res = {};
    // (a) Entry 151's DR3 histogram (10 km/s bins from 350, 709 stars) spread evenly inside each bin, errors 5 km/s (its median).
    const H = [[350, 167], [360, 139], [370, 87], [380, 79], [390, 75], [400, 51], [410, 30], [420, 32], [430, 22], [440, 13], [450, 2], [460, 6], [470, 4], [480, 1], [490, 1]];
    const st = []; H.forEach(([b, c]) => { for (let i = 0; i < c; i++) st.push({ v: b + 10 * (i + 0.5) / c, e: 5 }); });
    // Entry 151's five fastest stars carry their own errors (vesc_results.json "fastest": 497.4 +- 22.3, 483.7 +- 12.5, 475.8 +- 0.9, 474.8 +- 2.3, 473.0 +- 10.9)
    const fast = [[497.4, 22.3], [483.7, 12.5], [475.8, 0.9], [474.8, 2.3], [473.0, 10.9]];
    const st2 = st.filter(s => s.v < 470).concat(fast.map(([v, e]) => ({ v, e })));
    res.dr3_hist = fit(st); res.dr3_hist_fastest = fit(st2);
    console.log('DR3 histogram, errors 5: ' + JSON.stringify({ n: res.dr3_hist.n, vesc: res.dr3_hist.vesc, lo: res.dr3_hist.lo, hi: res.dr3_hist.hi, k: res.dr3_hist.k, d482: res.dr3_hist.d482 }));
    console.log('DR3 histogram, fastest five with their errors: ' + JSON.stringify({ n: res.dr3_hist_fastest.n, vesc: res.dr3_hist_fastest.vesc, lo: res.dr3_hist_fastest.lo, hi: res.dr3_hist_fastest.hi, k: res.dr3_hist_fastest.k, d482: res.dr3_hist_fastest.d482 }));
    // (b) synthetic tails: vesc 500 and 520, k 3; 700 and 1,500 stars above 350; errors log-normal, median 5 km/s
    res.synthetic = [];
    for (const [ve, k] of [[500, 3], [520, 3]]) for (const n of [700, 1500]) {
      const r = [];
      for (let rep = 0; rep < 6; rep++) { const rnd = mulberry32(1000 * ve + n + rep); const f = fit(drawTail(Math.round(n * 1.02), ve, k, 350, rnd, 5));
        r.push({ vesc: f.vesc, lo: f.lo, hi: f.hi, k: f.k }); }
      const cover = r.filter(x => x.lo <= ve && ve <= x.hi).length;
      res.synthetic.push({ true_vesc: ve, k, n, fits: r, covered_1sigma: cover + '/' + r.length,
                           mean: r.reduce((a, x) => a + x.vesc, 0) / r.length, mean_halfwidth: r.reduce((a, x) => a + (x.hi - x.lo) / 2, 0) / r.length });
      console.log(`synthetic vesc ${ve} k ${k} n ${n}: fits ${r.map(x => x.vesc).join(' ')}; mean half-width ${res.synthetic[res.synthetic.length - 1].mean_halfwidth.toFixed(1)}; 1 sigma covers ${cover}/6`);
    }
    // (c) the error calibration: 8 synthetic tails (vesc 500, k 3, 1,500 stars, errors median 5), each bootstrapped 30 times on a
    // coarser grid (vesc step 4, k step 0.2); does the profile interval, and the bootstrap half-width, cover 500?
    const keepGrid = [CFG.vescGrid, CFG.kGrid]; CFG.vescGrid = [440, 740, 4]; CFG.kGrid = [0.6, 7.0, 0.2];
    res.coverage = [];
    for (let rep = 0; rep < 8; rep++) {
      const st = drawTail(Math.round(1500 * 1.02), 500, 3, 350, mulberry32(9100 + 37 * rep + 1500), 5);
      const f = fit(st), b = bootstrap(st, f, 30), bw = 0.5 * (b.q84 - b.q16);
      res.coverage.push({ rep, vesc: f.vesc, k: f.k, profile: [f.lo, f.hi], boot_q16: b.q16, boot_q84: b.q84, boot_halfwidth: bw,
                          profile_covers: f.lo <= 500 && 500 <= f.hi, boot_covers: Math.abs(f.vesc - 500) <= Math.max(bw, f.vesc - f.lo, f.hi - f.vesc) });
      console.log('coverage ' + JSON.stringify(res.coverage[res.coverage.length - 1]));
    }
    // (d) end to end: 2,200 synthetic Gaia rows (true vesc 520, k 3 above 300 km/s, isotropic, 0.3-3 kpc), through speeds(), the
    // variants, a 6-sample bootstrap and the decision, on the coarse grid.
    const sav = CFG.nboot; CFG.nboot = 6;
    res.end_to_end = runAll(syntheticRows(2200, 520, 3), s => console.log('  e2e ' + s));
    delete res.end_to_end.bootstrap.fits; ['main'].concat(Object.keys(res.end_to_end.variants)).forEach(k => { const r = k === 'main' ? res.end_to_end.main : res.end_to_end.variants[k]; if (r) delete r.profile; });
    CFG.nboot = sav; CFG.vescGrid = keepGrid[0]; CFG.kGrid = keepGrid[1];
    return res;
  }
  function syntheticRows(N, VE, K) {
    const rnd = mulberry32(4242), g = () => gauss(rnd), rows = [], SUN = CFG.sun;
    for (let i = 0; i < N; i++) {
      const a = 2 * Math.PI * rnd(), d = Math.asin(2 * rnd() - 1), dist = Math.cbrt(0.027 + rnd() * (27 - 0.027)), plx = 1 / dist;
      const v = VE - (VE - 300) * Math.pow(rnd(), 1 / (K + 1)), dir = [g(), g(), g()], nn = Math.hypot(dir[0], dir[1], dir[2]);
      const hel = dir.map((x, j) => v * x / nn - SUN[j]);
      const e = [0, 1, 2].map(c => T[0][c] * hel[0] + T[1][c] * hel[1] + T[2][c] * hel[2]);
      const dot = (p, q) => p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
      const rv = dot(e, [Math.cos(d) * Math.cos(a), Math.cos(d) * Math.sin(a), Math.sin(d)]);
      const va = dot(e, [-Math.sin(a), Math.cos(a), 0]), vd = dot(e, [-Math.sin(d) * Math.cos(a), -Math.sin(d) * Math.sin(a), Math.cos(d)]);
      const pe = plx / 25, pme = 0.02, rve = 1 + 2 * rnd();
      const row = { source_id: i, ra: a * 180 / Math.PI, dec: d * 180 / Math.PI, parallax: plx + pe * g(), parallax_error: pe, pmra: va * plx / 4.74047 + pme * g(),
        pmra_error: pme, pmdec: vd * plx / 4.74047 + pme * g(), pmdec_error: pme, radial_velocity: rv + rve * g(), radial_velocity_error: rve,
        grvs_mag: rnd() < 0.8 ? 8 + 4 * rnd() : 12 + rnd(), rv_chisq_pvalue: rnd(), rv_renormalised_gof: 1 + rnd() };
      for (const k in row) row[k] = String(row[k]);
      rows.push(row);
    }
    return rows;
  }

  // The fit takes about 25 s per run for 1,000 stars and the bootstrap 50 runs, so on the archive page it runs in a Web Worker built
  // from this file's own text:  V.startWorker(SRC, rows, 'dr4')  where SRC is this file as a string; progress in window.__vescLog[tag],
  // the result in window.__vescOut[tag].
  function startWorker(src, rows, tag) {
    const w = new Worker(URL.createObjectURL(new Blob([src], { type: 'text/javascript' })));
    window.__vescLog = window.__vescLog || {}; window.__vescOut = window.__vescOut || {}; window.__vescLog[tag] = [];
    w.onmessage = e => { if (e.data.log) window.__vescLog[tag].push(e.data.log); if (e.data.done) window.__vescOut[tag] = e.data.done; };
    w.onerror = e => window.__vescLog[tag].push('error: ' + e.message);
    w.postMessage({ rows }); return w;
  }

  const api = { CFG, vgc, speeds, fit, bootstrap, runAll, decide, tap, checkSchema, query, adqlVgc2, rehearse, drawTail, mulberry32, startWorker };
  if (typeof window !== 'undefined') window.__vescDR4 = api;
  if (typeof window === 'undefined' && typeof self !== 'undefined' && typeof module === 'undefined') {     // inside the Web Worker
    self.onmessage = e => { const R = runAll(e.data.rows, s => self.postMessage({ log: s })); self.postMessage({ done: R }); };
  }
  if (typeof module !== 'undefined' && module.exports) {
    module.exports = api;
    if (require.main === module && process.argv[2] === 'rehearse') {
      const res = rehearse();
      require('fs').writeFileSync(require('path').join(__dirname, 'vesc_dr4_rehearsal.json'), JSON.stringify(res, null, 1));
      console.log('wrote code/vesc_dr4_rehearsal.json');
    }
  }
})(this);
