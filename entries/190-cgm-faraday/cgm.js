// Entry 190: is the minor-axis Faraday excess around nearby galaxies (Heesen et al. 2023) seen at 0.9 GHz?
// The rule is frozen in Workbench section 190 ("the rule, frozen first") before any galaxy of RC3 or Cosmicflows-4 is placed
// on the SPICE-RACS sky.
//
// The claim.  Heesen et al. (2023, A&A 670, L23; arXiv:2302.06617), with 2,461 LoTSS DR2 RMs at 144 MHz and 183 galaxies of the
// Palomar sample (B_T <= 12.5, Dec > 0): no excess of |RRM| near galaxies in general; but for galaxies inclined at i >= 55 deg
// and sight lines within 45 deg of the minor axis, the median |RRM| at impact parameters b < 100 kpc is 7.8 +- 0.9 rad/m^2
// against a flat 4.1 +- 0.2 (binned medians, 100-1000 kpc): an excess of 3.7 +- 0.9 (4.1 sigma), or +- 1.3 (2.8 sigma) with a
// running-median background, from 29 sight lines.  They read it as a magnetized circumgalactic medium, a few tenths of a uG.
//
// This test.  The same definitions on SPICE-RACS DR2 at 0.9 GHz, about ten times denser, over the southern sky.
//   Galaxies  RC3 (VizieR VII/155): BT <= 12.5, Dec <= +45 deg, |b| >= 20 deg.  Distance from Cosmicflows-4 (J/ApJ/944/94,
//             table2, DM, matched by PGC); without it, VGSR/70 Mpc if VGSR > 500 km/s; otherwise the galaxy is dropped.  Kept if
//             1 < d <= 110 Mpc.  Inclination from RC3's log R25 with intrinsic axis ratio 0.2: cos^2 i = (q^2 - 0.04)/0.96,
//             q = 10^-R25 (i = 90 deg for q <= 0.2); position angle of the major axis from RC3.
//   Sources   SPICE-RACS DR2 (VizieR J/other/PASA/43.89/srdr2): Flag5-Flag8 (snr, leakage, channel, Stokes I fit) all 0, finite
//             RM, e_RM > 0; rows merged per SourceID by inverse-variance weights at the first row's position (Entry 171);
//             |b| >= 20 deg.  RRM = RM - median RM of the other sources within 3 deg (at least 10), as in Entries 171 and 176.
//   Geometry  impact parameter b = 17.453 * theta(deg) * d(Mpc) kpc to every galaxy; each source keeps the galaxy giving the
//             smallest b (Heesen's rule).  Azimuth phi = angle between the source's direction from the galaxy and the galaxy's
//             minor axis, folded to 0-90 deg.
//   Statistic sample M: sources whose galaxy has i >= 55 deg (and a PA), with phi < 45 deg.  E = median |RRM| of M at b < 100 kpc
//             minus the mean of the nine median |RRM| of M in 100-kpc bins from 100 to 1000 kpc.
//   Null      the galaxy list turned in Galactic longitude by 200 angles drawn uniformly in 10-350 deg (seed 20261190), every
//             galaxy keeping its b, distance, inclination and PA; E recomputed.  t = (E - mean)/sd.
//   Decision  fewer than 30 sight lines in M at b < 100 kpc: not tested.  t >= 3: seen; replicated if |E - 3.7| <= 2 sqrt(sd^2 +
//             0.9^2) (the published bootstrap error), otherwise seen but not of the published size.  |t| < 2 and E + 3 sd < 3.7:
//             not seen.  Otherwise unresolved.  The tension with 3.7 is reported with both the 0.9 and the 1.3 published errors.
//
// Browser use, on a vizier.cfa.harvard.edu tab, after pasting this file:
//   const G = await __cgm.galaxies(); const S = await __cgm.sources(); const R = __cgm.run(G, S);
// Node use (synthetic power study): node entries/190-cgm-faraday/cgm.js synthetic

(function () {
  const D2R = Math.PI / 180, KPC_PER_DEG_MPC = 17.4533;
  const CFG = { btMax: 12.5, decMax: 45, bMin: 20, dMin: 1, dMax: 110, q0: 0.2, iMin: 55, phiMax: 45, bIn: 100, bBg: [100, 1000], binW: 100,
                fgRadius: 3, fgMin: 10, nNull: 200, seed: 20261190, minIn: 30, claim: 3.7, claimErr: 0.9 };
  const MG = [[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]];

  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  const unit = (ra, dec) => [Math.cos(dec * D2R) * Math.cos(ra * D2R), Math.cos(dec * D2R) * Math.sin(ra * D2R), Math.sin(dec * D2R)];
  function toGal(ra, dec) { const v = unit(ra, dec), g = MG.map(r => r[0] * v[0] + r[1] * v[1] + r[2] * v[2]);
    return [((Math.atan2(g[1], g[0]) / D2R) + 360) % 360, Math.asin(Math.max(-1, Math.min(1, g[2]))) / D2R]; }
  function fromGal(l, b) { const g = unit(l, b); const v = [0, 1, 2].map(c => MG[0][c] * g[0] + MG[1][c] * g[1] + MG[2][c] * g[2]);
    return [((Math.atan2(v[1], v[0]) / D2R) + 360) % 360, Math.asin(Math.max(-1, Math.min(1, v[2]))) / D2R]; }
  function sepDeg(a, b) { const d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; return Math.acos(Math.max(-1, Math.min(1, d))) / D2R; }
  // position angle (east of north) of point 2 seen from point 1
  function posAngle(ra1, de1, ra2, de2) { const a1 = ra1 * D2R, d1 = de1 * D2R, a2 = ra2 * D2R, d2 = de2 * D2R;
    const y = Math.sin(a2 - a1) * Math.cos(d2), x = Math.cos(d1) * Math.sin(d2) - Math.sin(d1) * Math.cos(d2) * Math.cos(a2 - a1);
    return ((Math.atan2(y, x) / D2R) + 360) % 360; }
  function median(a) { if (!a.length) return NaN; const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  function inclination(R25) { if (!isFinite(R25)) return NaN; const q = Math.pow(10, -R25); if (q <= CFG.q0) return 90;
    return Math.acos(Math.sqrt((q * q - CFG.q0 * CFG.q0) / (1 - CFG.q0 * CFG.q0))) / D2R; }

  // ---------------------------------------------------------------- neighbour search: sources sorted by declination; a candidate list
  // is the declination band dec +- rad, cut by an RA window wide enough for the band (no cut when the band reaches a pole).  The
  // caller applies the exact separation.  (A cell grid used first missed 1.6% of pairs near the poles; this has no such gap.)
  function makeGrid(pts) {
    const ord = pts.map((p, n) => n).sort((x, y) => pts[x].dec - pts[y].dec), decs = ord.map(n => pts[n].dec);
    const lb = x => { let lo = 0, hi = decs.length; while (lo < hi) { const m = (lo + hi) >> 1; if (decs[m] < x) lo = m + 1; else hi = m; } return lo; };
    return { near(ra, dec, rad) {
      const i0 = lb(dec - rad), i1 = lb(dec + rad + 1e-12), out = [];
      const top = Math.abs(dec) + rad;
      if (top >= 89.999) { for (let i = i0; i < i1; i++) out.push(ord[i]); return out; }
      const w = Math.asin(Math.min(1, Math.sin(rad * D2R) / Math.cos(top * D2R))) / D2R + 1e-9;   // half-width in RA at the band's widest
      for (let i = i0; i < i1; i++) { const n = ord[i]; let da = Math.abs(pts[n].ra - ra) % 360; if (da > 180) da = 360 - da; if (da <= w) out.push(n); }
      return out; } };
  }

  // ---------------------------------------------------------------- sources: merge, foreground, RRM
  function prepareSources(rows) {
    const by = new Map();
    for (const r of rows) { const w = 1 / (r.e * r.e); const s = by.get(r.sid); if (!s) by.set(r.sid, { ra: r.ra, dec: r.dec, sw: w, swx: w * r.rm });
      else { s.sw += w; s.swx += w * r.rm; } }
    const src = []; for (const [sid, s] of by) { const [l, b] = toGal(s.ra, s.dec); src.push({ sid, ra: s.ra, dec: s.dec, l, b, rm: s.swx / s.sw, e: 1 / Math.sqrt(s.sw), v: unit(s.ra, s.dec) }); }
    const grid = makeGrid(src);
    for (const s of src) { const cand = grid.near(s.ra, s.dec, CFG.fgRadius); const vals = [];
      for (const n of cand) { const o = src[n]; if (o === s) continue; if (sepDeg(s.v, o.v) <= CFG.fgRadius) vals.push(o.rm); }
      s.nfg = vals.length; s.rrm = vals.length >= CFG.fgMin ? s.rm - median(vals) : NaN; }
    return src.filter(s => Math.abs(s.b) >= CFG.bMin && isFinite(s.rrm));
  }

  // ---------------------------------------------------------------- assignment: each source to the galaxy of smallest impact parameter
  function assign(src, gals, grid) {
    const best = src.map(() => ({ b: Infinity, k: -1, phi: NaN }));
    gals.forEach((g, k) => {
      const reach = CFG.bBg[1] / (KPC_PER_DEG_MPC * g.d);                   // degrees for 1000 kpc
      const gv = unit(g.ra, g.dec);
      for (const n of grid.near(g.ra, g.dec, reach)) { const s = src[n]; const th = sepDeg(gv, s.v); if (th > reach) continue;
        const bb = KPC_PER_DEG_MPC * th * g.d;
        if (bb < best[n].b) { let phi = NaN; if (isFinite(g.pa)) { const pa = posAngle(g.ra, g.dec, s.ra, s.dec), minor = (g.pa + 90) % 180;
            let dphi = Math.abs(((pa - minor) % 180 + 180) % 180); if (dphi > 90) dphi = 180 - dphi; phi = dphi; }
          best[n] = { b: bb, k, phi }; } }
    });
    return best;
  }
  function statistic(src, gals, best, sel) {
    const inn = [], bins = Array.from({ length: 9 }, () => []);
    src.forEach((s, n) => { const a = best[n]; if (a.k < 0) return; const g = gals[a.k]; if (!sel(g, a)) return;
      const x = Math.abs(s.rrm); if (a.b < CFG.bIn) inn.push(x); else if (a.b < CFG.bBg[1]) bins[Math.min(8, Math.floor((a.b - CFG.bBg[0]) / CFG.binW))].push(x); });
    const meds = bins.map(median); const bg = meds.filter(isFinite).reduce((p, x) => p + x, 0) / meds.filter(isFinite).length;
    return { nIn: inn.length, medIn: median(inn), bg, binMedians: meds, binCounts: bins.map(b => b.length), E: median(inn) - bg, inVals: inn };
  }
  const SEL = {
    minor: (g, a) => g.i >= CFG.iMin && isFinite(a.phi) && a.phi < CFG.phiMax,
    major: (g, a) => g.i >= CFG.iMin && isFinite(a.phi) && a.phi >= CFG.phiMax,
    all: () => true,
    lowInc: (g, a) => isFinite(g.i) && g.i < CFG.iMin,
    minor_south: (g, a) => g.dec < 0 && g.i >= CFG.iMin && isFinite(a.phi) && a.phi < CFG.phiMax,   // galaxies Heesen et al. could not use
    minor_disc: (g, a) => g.T >= 0 && g.i >= CFG.iMin && isFinite(a.phi) && a.phi < CFG.phiMax,      // disc galaxies only, as Entry 19
  };

  function run(gals, rows, log) {
    log = log || (s => console.log(s));
    const src = Array.isArray(rows) && rows.length && rows[0].rrm !== undefined ? rows : prepareSources(rows);
    const grid = makeGrid(src);
    const best = assign(src, gals, grid);
    const out = { counts: { galaxies: gals.length, inclined_with_pa: gals.filter(g => g.i >= CFG.iMin && isFinite(g.pa)).length, sources: src.length,
                            assigned: best.filter(a => a.k >= 0).length } };
    for (const k in SEL) { const r = statistic(src, gals, best, SEL[k]); delete r.inVals; out[k] = r; }
    log('minor: ' + JSON.stringify({ nIn: out.minor.nIn, medIn: out.minor.medIn, bg: out.minor.bg, E: out.minor.E }));
    // null: galaxy list turned in Galactic longitude
    const rnd = mulberry32(CFG.seed), En = [], EnAll = [], EnS = [];
    for (let r = 0; r < CFG.nNull; r++) { const dl = 10 + 340 * rnd();
      const gr = gals.map(g => { const [ra, dec] = fromGal((g.l + dl) % 360, g.b); return Object.assign({}, g, { ra, dec }); });
      const br = assign(src, gr, grid); En.push(statistic(src, gr, br, SEL.minor).E); EnAll.push(statistic(src, gr, br, SEL.all).E);
      EnS.push(statistic(src, gr, br, SEL.minor_south).E); }
    const ok = En.filter(isFinite), mu = ok.reduce((p, x) => p + x, 0) / ok.length, sd = Math.sqrt(ok.reduce((p, x) => p + (x - mu) * (x - mu), 0) / (ok.length - 1));
    const okA = EnAll.filter(isFinite), muA = okA.reduce((p, x) => p + x, 0) / okA.length, sdA = Math.sqrt(okA.reduce((p, x) => p + (x - muA) * (x - muA), 0) / (okA.length - 1));
    out.null = { n: ok.length, mean: mu, sd, all_mean: muA, all_sd: sdA };
    const okS = EnS.filter(isFinite), muS = okS.reduce((p, x) => p + x, 0) / okS.length, sdS = Math.sqrt(okS.reduce((p, x) => p + (x - muS) * (x - muS), 0) / (okS.length - 1));
    out.null.south_mean = muS; out.null.south_sd = sdS;
    out.t = (out.minor.E - mu) / sd; out.t_all = (out.all.E - muA) / sdA; out.t_south = (out.minor_south.E - muS) / sdS;
    out.decision = decide(out);
    log('null: ' + JSON.stringify(out.null) + ' t ' + out.t.toFixed(2) + '; decision: ' + out.decision);
    return out;
  }
  // The published excess carries its own error (0.9 by bootstrap, 1.3 with a running-median background), so "replicated" compares
  // the two measurements with both errors; "not seen" is a statement about this measurement, and the tension with the published
  // value is reported with both errors.
  function decide(out) {
    const E = out.minor.E, sd = out.null.sd, both = Math.sqrt(sd * sd + CFG.claimErr * CFG.claimErr);
    out.tension = { with_bootstrap_error: (CFG.claim - E) / both, with_conservative_error: (CFG.claim - E) / Math.sqrt(sd * sd + 1.3 * 1.3),
                    upper95: E + 1.645 * sd };
    if (out.minor.nIn < CFG.minIn) return 'not tested (fewer than ' + CFG.minIn + ' sight lines within 100 kpc on the minor axis of inclined galaxies)';
    if (out.t >= 3) return Math.abs(E - CFG.claim) <= 2 * both ? 'replicated: an excess is seen at 0.9 GHz, of the published size'
                                                                 : 'seen: an excess at 0.9 GHz, but not of the published size';
    if (Math.abs(out.t) < 2 && E + 3 * sd < CFG.claim) return 'not seen: no excess at 0.9 GHz, and 3.7 rad/m^2 is excluded at 3 sd by this measurement';
    return 'unresolved';
  }

  // ---------------------------------------------------------------- data (browser, VizieR CfA mirror)
  async function tsv(src, cols, extra) {
    const url = '/viz-bin/asu-tsv?-source=' + encodeURIComponent(src) + '&-out.max=unlimited&-oc.form=dec&-out=' + cols.join(',') + (extra || '');
    const t = await (await fetch(url)).text();
    const L = t.split('\n').filter(l => l && !l.startsWith('#')); const H = L[0].split('\t');
    return L.slice(3).map(l => { const v = l.split('\t'), o = {}; H.forEach((h, i) => o[h.trim()] = (v[i] || '').trim()); return o; });
  }
  async function galaxies() {
    const rc3 = await tsv('VII/155/rc3', ['_RAJ2000', '_DEJ2000', 'GLON', 'GLAT', 'name', 'PGC', 'T', 'R25', 'PA', 'BT', 'VGSR'], '&BT=' + encodeURIComponent('<=12.5'));
    const cf4 = await tsv('J/ApJ/944/94/table2', ['PGC', 'DM']);
    const dm = new Map(); cf4.forEach(r => { if (r.DM !== '') dm.set(+r.PGC, +r.DM); });
    const out = [];
    for (const r of rc3) {
      const ra = +r._RAJ2000, dec = +r._DEJ2000, bt = r.BT === '' ? NaN : +r.BT; if (!(bt <= CFG.btMax) || !(dec <= CFG.decMax)) continue;
      const l = +r.GLON, b = +r.GLAT; if (Math.abs(b) < CFG.bMin) continue;
      const pgc = +String(r.PGC).replace(/[^0-9]/g, ''); let d = NaN, dsrc = '';
      if (dm.has(pgc)) { d = Math.pow(10, (dm.get(pgc) - 25) / 5); dsrc = 'CF4'; } else if (r.VGSR !== '' && +r.VGSR > 500) { d = +r.VGSR / 70; dsrc = 'VGSR'; }
      if (!(d > CFG.dMin && d <= CFG.dMax)) continue;
      out.push({ name: r.name, pgc, ra, dec, l, b, d, dsrc, T: r.T === '' ? NaN : +r.T, R25: r.R25 === '' ? NaN : +r.R25, i: inclination(r.R25 === '' ? NaN : +r.R25),
                 pa: r.PA === '' ? NaN : +r.PA, bt });
    }
    return out;
  }
  async function sources(decBands) {
    decBands = decBands || [[-90, -60], [-60, -40], [-40, -25], [-25, -10], [-10, 5], [5, 20], [20, 35], [35, 50]];
    const rows = [];
    for (const [lo, hi] of decBands) {
      const part = await tsv('J/other/PASA/43.89/srdr2', ['RAJ2000', 'DEJ2000', 'RM', 'e_RM', 'SourceID'],
        '&Flag5=0&Flag6=0&Flag7=0&Flag8=0&DEJ2000=' + encodeURIComponent(lo + '..' + hi));
      for (const r of part) { const rm = +r.RM, e = +r.e_RM; if (r.RM === '' || !isFinite(rm) || !(e > 0)) continue; if (+r.DEJ2000 === hi && hi !== 50) continue;
        rows.push({ ra: +r.RAJ2000, dec: +r.DEJ2000, rm, e, sid: r.SourceID }); }
    }
    return rows;
  }

  // ---------------------------------------------------------------- synthetic power study (Node): no catalogue is read
  function synthetic() {
    const res = [];
    for (const inj of [0, 3.7]) for (const rep of [0, 1, 2]) {
      const rnd = mulberry32(7000 + 100 * rep + (inj ? 1 : 0)), g = () => { let u = 0, v = 0; while (!u) u = rnd(); while (!v) v = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
      // galaxies: 500 in the footprint, distances log-normal around 18 Mpc (3-110), cos i uniform, PA uniform
      const gals = []; while (gals.length < 500) { const ra = 360 * rnd(), dec = Math.asin(2 * rnd() - 1) / D2R; if (dec > CFG.decMax) continue;
        const [l, b] = toGal(ra, dec); if (Math.abs(b) < CFG.bMin) continue; const d = Math.min(110, Math.max(3, 18 * Math.exp(0.8 * g())));
        const i = Math.acos(rnd()) / D2R; gals.push({ ra, dec, l, b, d, i, pa: 180 * rnd() }); }
      // sources: 3.7 per square degree on |b| >= 20, Dec <= 49; RRM Student t(4) with MAD-sigma 8.4 rad/m^2
      const src = []; const area = 4 * Math.PI / (D2R * D2R); const N = Math.round(3.7 * area);
      for (let n = 0; n < N; n++) { const ra = 360 * rnd(), dec = Math.asin(2 * rnd() - 1) / D2R; if (dec > 49) continue; const [l, b] = toGal(ra, dec); if (Math.abs(b) < CFG.bMin) continue;
        let tt; { let z = g(), c2 = 0; for (let k = 0; k < 4; k++) { const y = g(); c2 += y * y; } tt = z / Math.sqrt(c2 / 4); }
        src.push({ ra, dec, l, b, v: unit(ra, dec), rrm: 8.4 / 1.12 * tt }); }
      // injection: sight lines within 100 kpc of an inclined galaxy's minor axis get an extra Gaussian RM of 10 rad/m^2 rms
      if (inj) { const grid = makeGrid(src), best = assign(src, gals, grid);
        src.forEach((s, n) => { const a = best[n]; if (a.k >= 0 && a.b < 100 && SEL.minor(gals[a.k], a)) s.rrm += 10 * g(); }); }
      const R = run(gals, src, () => {});
      res.push({ injected: inj, rep, nIn: R.minor.nIn, E: R.minor.E, null_sd: R.null.sd, t: R.t, decision: R.decision, medIn: R.minor.medIn, bg: R.minor.bg });
      console.log(JSON.stringify(res[res.length - 1]));
    }
    return res;
  }

  const api = { CFG, run, decide, galaxies, sources, prepareSources, assign, statistic, synthetic, inclination, posAngle, toGal, fromGal, makeGrid };
  if (typeof window !== 'undefined') window.__cgm = api;
  if (typeof module !== 'undefined' && module.exports) { module.exports = api;
    if (require.main === module && process.argv[2] === 'synthetic') { CFG.nNull = 60; const r = synthetic();
      require('fs').writeFileSync(require('path').join(__dirname, 'synthetic.json'), JSON.stringify({ note: 'synthetic galaxies and sources; 60 null rotations each; no catalogue read', runs: r }, null, 1)); } }
})();
