// Entry 191: do the Milky Way's high-velocity clouds carry magnetic fields?  A stacked Faraday test on SPICE-RACS DR2.
// The rule is frozen in Workbench section 191 ("the rule, frozen first") before any SPICE-RACS rotation measure is placed
// against a cloud.  Before freezing, only the cloud catalogue was read (HI positions, sizes, velocities and peak columns), to size
// the test and to set the Magellanic zone.
//
// The question.  Faraday rotation has found fields of several uG in a few single high-velocity clouds (HVCs): a Leading Arm cloud
// (McClure-Griffiths et al. 2010, about 6 uG from 48 NVSS RMs), the Smith Cloud (Hill et al. 2013; Betti et al. 2019), and a
// coherent 0.3 uG across the Magellanic Bridge (Kaczmarek et al. 2017).  Those clouds were studied because they showed rotation.
// A field draped over a cloud would help it survive its fall through the hot halo, so whether HVCs are typically magnetized
// bears on how the halo feeds the disc.  No stacked test over an HVC catalogue was found in the literature (30 November 2026).
//
// This test.
//   Clouds     HIPASS HVC catalogue (Putman et al. 2002, VizieR J/AJ/123/873/table1, 1,997 rows, Dec < +2 deg; the 41 rows that
//              name a galaxy (GName) are dropped): Galactic l, b,
//              VLSR, semi-axes of the half-power ellipse (deg) and peak N_HI (1e20 cm^-2).  Cloud radius r = sqrt(a b), the circle
//              of the same area (the catalogue does not document the frame of its position angle, so the orientation is not used).
//              Kept if |b| >= 20 deg and outside the Magellanic zone Z.
//   Zone Z     the LMC, SMC and Bridge, which carry their own rotation: -22 <= L_MS <= +12 deg and |B_MS| <= 20 deg in the
//              Magellanic Stream frame of Nidever et al. (2008): pole at (l, b) = (188.5, -7.5); L_MS = 0 at the LMC centre
//              (280.47, -32.75); L_MS decreases along the Stream.  Clouds and sources in Z are dropped.
//   Sources    SPICE-RACS DR2 (VizieR J/other/PASA/43.89/srdr2) as in Entry 190: Flag5-Flag8 all 0, finite RM, e_RM > 0, rows
//              merged per SourceID by inverse-variance weights at the first row's position; |b| >= 20 deg; outside Z.
//   Classes    d = angle from a source to a cloud centre.  On: d <= r for some cloud (assigned to the cloud of smallest d/r).
//              Edge: not on, and d <= max(2r, r + 0.5 deg) for some cloud.  Off: neither.  Control: off, and d - r <= 3 deg for
//              some cloud (labelled by the cloud of smallest d - r).
//   Foreground for on, edge and control sources: median RM of the off sources within 3 deg (the source itself excluded); if fewer
//              than 10, within 6 deg; if still fewer, the source is dropped.  RRM = RM - foreground.  Only off sources set the
//              foreground, so a cloud's own rotation is not subtracted from it.
//   Statistic  E = median |RRM| of on sources - median |RRM| of control sources.
//   Null       the cloud list turned in Galactic longitude by 200 angles drawn uniformly in 10-350 deg (seed 20261191), each cloud
//              keeping b, r and its labels; classes, foregrounds and E recomputed for each.  t = (E - mean)/sd.
//   Decision   fewer than 100 on sources: not tested.  t >= 3: seen (magnetized HVC gas in the stack).  |t| < 2: not seen, with
//              the 95% upper bound on the added rotation.  Otherwise unresolved.
//   Reported, not deciding: E for Magellanic Stream clouds (-110 <= L_MS <= -25, |B_MS| <= 20), Leading Arm clouds (L_MS > 12,
//              |B_MS| <= 30), clouds above and at or below the median peak N_HI, and clouds with r >= 0.5 deg; for each, the signed
//              difference of median RRM, on minus control (a coherent field like the Bridge's); and E for the edge class (draped
//              interfaces).  Each against the same rotations.
//   Conversion if RRM is Gaussian, median |RRM| = 0.6745 sigma, so an added rotation of rms sigma_c gives
//              sigma_c = sqrt(m_on^2 - m_ctrl^2) / 0.6745.  With an ionized column equal to the median peak N_HI of the clouds,
//              sigma_c = 0.812 N_e B_par gives an illustrative field.
//
// Browser use, on a vizier.cfa.harvard.edu tab, after pasting this file:
//   const C = await __hvc.clouds(); const S = __hvc.prepare(await __hvc.sources()); const R = __hvc.run(C, S);
// Synthetic power study (no rotation measure read; real cloud positions): __hvc.synthetic(C)

(function () {
  const D2R = Math.PI / 180;
  const CFG = { bMin: 20, edgeMult: 2, edgeAdd: 0.5, ctrlReach: 3, fgR1: 3, fgR2: 6, fgMin: 10, nNull: 200, seed: 20261191, minOn: 100,
                zoneL: [-22, 12], zoneB: 20, msL: [-110, -25], msB: 20, laL: 12, laB: 30, bigR: 0.5 };
  const MG = [[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]];
  const KEYS = ['all', 'ms', 'la', 'hiN', 'loN', 'big', 'edge'];

  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  const unit = (lon, lat) => [Math.cos(lat * D2R) * Math.cos(lon * D2R), Math.cos(lat * D2R) * Math.sin(lon * D2R), Math.sin(lat * D2R)];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  function toGal(ra, dec) { const v = unit(ra, dec), g = MG.map(r => r[0] * v[0] + r[1] * v[1] + r[2] * v[2]);
    return [((Math.atan2(g[1], g[0]) / D2R) + 360) % 360, Math.asin(Math.max(-1, Math.min(1, g[2]))) / D2R]; }
  function fromGal(l, b) { const g = unit(l, b); const v = [0, 1, 2].map(c => MG[0][c] * g[0] + MG[1][c] * g[1] + MG[2][c] * g[2]);
    return [((Math.atan2(v[1], v[0]) / D2R) + 360) % 360, Math.asin(Math.max(-1, Math.min(1, v[2]))) / D2R]; }
  function median(a) { if (!a.length) return NaN; const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  function msd(a) { const ok = a.filter(isFinite); const m = ok.reduce((p, x) => p + x, 0) / ok.length;
    return { n: ok.length, mean: m, sd: Math.sqrt(ok.reduce((p, x) => p + (x - m) * (x - m), 0) / (ok.length - 1)) }; }

  // Magellanic Stream frame (Nidever et al. 2008), built from its pole and the LMC centre in Galactic coordinates
  const MSP = unit(188.5, -7.5), L0 = unit(280.47, -32.75);
  const MSX = (() => { const p = dot(L0, MSP), x = L0.map((v, i) => v - p * MSP[i]), n = Math.hypot(...x); return x.map(v => v / n); })();
  const MSY = [MSP[1] * MSX[2] - MSP[2] * MSX[1], MSP[2] * MSX[0] - MSP[0] * MSX[2], MSP[0] * MSX[1] - MSP[1] * MSX[0]];
  function msFrame(l, b) { const v = unit(l, b); return [Math.atan2(dot(v, MSY), dot(v, MSX)) / D2R, Math.asin(Math.max(-1, Math.min(1, dot(v, MSP)))) / D2R]; }
  function inZone(l, b) { const [L, B] = msFrame(l, b); return L >= CFG.zoneL[0] && L <= CFG.zoneL[1] && Math.abs(B) <= CFG.zoneB; }

  // neighbour search: 1-deg declination bands, each sorted by RA.  A query takes every band that meets dec +- rad and, in each, the
  // RA window ra +- w, with w wide enough for the highest |dec| reached (no RA cut when that reaches a pole).  It returns a superset;
  // the caller applies the exact separation.  (Entry 190 used one declination-sorted list with the same window; same candidates.)
  function makeGrid(pts) {
    const bands = Array.from({ length: 180 }, () => []);
    pts.forEach((p, n) => bands[Math.min(179, Math.max(0, Math.floor(p.dec + 90)))].push(n));
    const idx = bands.map(b => Int32Array.from(b.sort((x, y) => pts[x].ra - pts[y].ra))), ras = idx.map(b => Float64Array.from(b, n => pts[n].ra));
    const lb = (a, x) => { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < x) lo = m + 1; else hi = m; } return lo; };
    return { near(ra, dec, rad) {
      const k0 = Math.max(0, Math.floor(dec - rad + 90)), k1 = Math.min(179, Math.floor(dec + rad + 90)), out = [];
      const top = Math.abs(dec) + rad, all = top >= 89.999;
      const w = all ? 180 : Math.asin(Math.min(1, Math.sin(rad * D2R) / Math.cos(top * D2R))) / D2R + 1e-9;
      for (let k = k0; k <= k1; k++) { const I = idx[k], A = ras[k];
        if (all || w >= 180) { for (let i = 0; i < I.length; i++) out.push(I[i]); continue; }
        const lo = ra - w, hi = ra + w, spans = lo < 0 ? [[0, hi], [lo + 360, 360]] : hi > 360 ? [[lo, 360], [0, hi - 360]] : [[lo, hi]];
        for (const [a, b] of spans) { for (let i = lb(A, a), e = lb(A, b + 1e-12); i < e; i++) out.push(I[i]); } }
      return out; } };
  }

  function withEq(c) { const [ra, dec] = fromGal(c.l, c.b); return Object.assign({}, c, { ra, dec, v: unit(ra, dec) }); }

  // ---------------------------------------------------------------- one evaluation: classes, foregrounds, statistics
  function classify(src, grid, clouds) {
    const n = src.length, rho = new Float64Array(n).fill(Infinity), onK = new Int32Array(n).fill(-1), edge = new Uint8Array(n);
    const nearE = new Float64Array(n).fill(Infinity), nearK = new Int32Array(n).fill(-1);
    clouds.forEach((c, k) => {
      const eR = Math.max(CFG.edgeMult * c.r, c.r + CFG.edgeAdd), R = Math.max(eR, c.r + CFG.ctrlReach), cosR = Math.cos(R * D2R);
      for (const i of grid.near(c.ra, c.dec, R)) { const cd = dot(src[i].v, c.v); if (cd < cosR) continue;
        const d = Math.acos(Math.min(1, cd)) / D2R;
        if (d <= c.r) { const q = d / c.r; if (q < rho[i]) { rho[i] = q; onK[i] = k; } } else if (d <= eR) edge[i] = 1;
        if (d - c.r < nearE[i]) { nearE[i] = d - c.r; nearK[i] = k; } }
    });
    const cls = new Uint8Array(n);   // 1 on, 2 edge, 3 control, 0 off and far
    for (let i = 0; i < n; i++) cls[i] = onK[i] >= 0 ? 1 : edge[i] ? 2 : nearE[i] <= CFG.ctrlReach ? 3 : 0;
    return { cls, onK, nearK };
  }
  function evaluate(src, grid, clouds) {
    const n = src.length, { cls, onK, nearK } = classify(src, grid, clouds), rrm = new Float64Array(n).fill(NaN);
    const c1 = Math.cos(CFG.fgR1 * D2R), c2 = Math.cos(CFG.fgR2 * D2R);
    for (let i = 0; i < n; i++) { if (cls[i] === 0) continue; const s = src[i];
      let vals = [];
      for (const j of grid.near(s.ra, s.dec, CFG.fgR1)) { if (j === i || (cls[j] !== 0 && cls[j] !== 3)) continue; if (dot(s.v, src[j].v) >= c1) vals.push(src[j].rm); }
      if (vals.length < CFG.fgMin) { vals = [];
        for (const j of grid.near(s.ra, s.dec, CFG.fgR2)) { if (j === i || (cls[j] !== 0 && cls[j] !== 3)) continue; if (dot(s.v, src[j].v) >= c2) vals.push(src[j].rm); } }
      if (vals.length >= CFG.fgMin) rrm[i] = s.rm - median(vals); }
    const lab = (k, key) => k >= 0 && (key === 'all' || key === 'edge' || clouds[k].lab[key]);
    const out = { n_on_class: 0, n_edge_class: 0, n_ctrl_class: 0, n_dropped: 0 };
    for (let i = 0; i < n; i++) { if (cls[i] === 1) out.n_on_class++; if (cls[i] === 2) out.n_edge_class++; if (cls[i] === 3) out.n_ctrl_class++; if (cls[i] && !isFinite(rrm[i])) out.n_dropped++; }
    for (const key of KEYS) { const a = [], b = [], sa = [], sb = [];
      for (let i = 0; i < n; i++) { const x = rrm[i]; if (!isFinite(x)) continue;
        const inA = key === 'edge' ? cls[i] === 2 : cls[i] === 1 && lab(onK[i], key);
        if (inA) { a.push(Math.abs(x)); sa.push(x); } else if (cls[i] === 3 && lab(nearK[i], key)) { b.push(Math.abs(x)); sb.push(x); } }
      const mOn = median(a), mC = median(b);
      out[key] = { nOn: a.length, nCtrl: b.length, mOn, mCtrl: mC, E: mOn - mC, signed: median(sa) - median(sb),
                   nClouds: key === 'edge' ? NaN : new Set(onK.filter((k, i) => cls[i] === 1 && isFinite(rrm[i]) && lab(k, key))).size }; }
    return out;
  }

  function run(cloudsIn, src, log, nNull) {
    log = log || (s => console.log(s)); nNull = nNull || CFG.nNull;
    const grid = makeGrid(src), clouds = cloudsIn.map(withEq);
    const real = evaluate(src, grid, clouds);
    log('real: ' + JSON.stringify({ nOn: real.all.nOn, E: real.all.E, signed: real.all.signed }));
    const rnd = mulberry32(CFG.seed), nulls = [];
    for (let r = 0; r < nNull; r++) { const dl = 10 + 340 * rnd();
      nulls.push(evaluate(src, grid, cloudsIn.map(c => withEq(Object.assign({}, c, { l: (c.l + dl) % 360 }))))); }
    const nh = median(cloudsIn.map(c => c.nhi).filter(isFinite));
    const out = { counts: { clouds: cloudsIn.length, sources: src.length, on_class: real.n_on_class, edge_class: real.n_edge_class, ctrl_class: real.n_ctrl_class,
                            dropped_no_foreground: real.n_dropped, labels: Object.fromEntries(['ms', 'la', 'hiN', 'loN', 'big'].map(k => [k, cloudsIn.filter(c => c.lab[k]).length])) },
                  median_peak_NHI_1e20: nh, Ne_pc_cm3: nh * 1e20 / 3.0857e18, nNull, sets: {} };
    for (const k of KEYS) { const m = msd(nulls.map(x => x[k].E)), s = msd(nulls.map(x => x[k].signed));
      out.sets[k] = Object.assign({}, real[k], { null_mean: m.mean, null_sd: m.sd, null_n: m.n, t: (real[k].E - m.mean) / m.sd,
                                              signed_null_mean: s.mean, signed_null_sd: s.sd, t_signed: (real[k].signed - s.mean) / s.sd }); }
    out.decision = decide(out);
    log('decision: ' + out.decision + ' t ' + out.sets.all.t.toFixed(2));
    return out;
  }
  function decide(out) {
    const A = out.sets.all, mC = A.mCtrl, ex = A.E - A.null_mean, up = ex + 1.645 * A.null_sd;
    const sig = x => Math.sqrt(Math.max(0, (mC + Math.max(0, x)) * (mC + Math.max(0, x)) - mC * mC)) / 0.6745;
    out.bounds = { excess: ex, upper95: up, sigma_c: sig(ex), sigma_c_upper95: sig(up), B_par_uG: sig(ex) / (0.812 * out.Ne_pc_cm3),
                   B_par_upper95_uG: sig(up) / (0.812 * out.Ne_pc_cm3) };
    if (A.nOn < CFG.minOn) return 'not tested (fewer than ' + CFG.minOn + ' on-cloud sight lines)';
    if (A.t >= 3) return 'seen: the stacked high-velocity clouds add rotation';
    if (Math.abs(A.t) < 2) return 'not seen: no added rotation in the stacked high-velocity clouds';
    return 'unresolved';
  }

  // ---------------------------------------------------------------- data (browser, VizieR CfA mirror)
  async function tsv(src, cols, extra) {
    const url = '/viz-bin/asu-tsv?-source=' + encodeURIComponent(src) + '&-out.max=unlimited&-oc.form=dec&-out=' + cols.join(',') + (extra || '');
    const t = await (await fetch(url)).text();
    const L = t.split('\n').filter(l => l && !l.startsWith('#')); const H = L[0].split('\t').map(h => h.trim());
    return L.slice(3).map(l => { const v = l.split('\t'), o = {}; H.forEach((h, i) => o[h] = (v[i] || '').trim()); return o; });
  }
  async function clouds() {
    const rows = await tsv('J/AJ/123/873/table1', ['_Glon', '_Glat', 'VLSR', 'MajAxis', 'MinAxis', 'NHI', 'GName']);
    const out = [];
    for (const r of rows) { const l = +r._Glon, b = +r._Glat, a = +r.MajAxis, c = +r.MinAxis;
      if (r.GName !== '') continue;   // the 41 galaxies the catalogue lists among its anomalous-velocity sources
      if (r._Glon === '' || r._Glat === '' || !(a > 0 && c > 0) || Math.abs(b) < CFG.bMin || inZone(l, b)) continue;
      const [L, B] = msFrame(l, b); out.push({ l, b, r: Math.sqrt(a * c), vlsr: r.VLSR === '' ? NaN : +r.VLSR, nhi: r.NHI === '' ? NaN : +r.NHI, L, B }); }
    const nh = median(out.map(c => c.nhi).filter(isFinite));
    out.forEach(c => { c.lab = { ms: c.L >= CFG.msL[0] && c.L <= CFG.msL[1] && Math.abs(c.B) <= CFG.msB, la: c.L > CFG.laL && Math.abs(c.B) <= CFG.laB,
                                 hiN: c.nhi > nh, loN: c.nhi <= nh, big: c.r >= CFG.bigR }; });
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
  function prepare(rows) {
    const by = new Map();
    for (const r of rows) { const w = 1 / (r.e * r.e); const s = by.get(r.sid); if (!s) by.set(r.sid, { ra: r.ra, dec: r.dec, sw: w, swx: w * r.rm });
      else { s.sw += w; s.swx += w * r.rm; } }
    const src = [];
    for (const [sid, s] of by) { const [l, b] = toGal(s.ra, s.dec); if (Math.abs(b) < CFG.bMin || inZone(l, b)) continue;
      src.push({ sid, ra: s.ra, dec: s.dec, l, b, rm: s.swx / s.sw, e: 1 / Math.sqrt(s.sw), v: unit(s.ra, s.dec) }); }
    return src;
  }

  // ---------------------------------------------------------------- synthetic power study: real cloud positions, synthetic sky
  function synthetic(cloudsIn, injections, reps, nNull) {
    injections = injections || [0, 3, 6]; reps = reps || 2; nNull = nNull || 40;
    const res = [];
    for (const inj of injections) for (let rep = 0; rep < reps; rep++) {
      const rnd = mulberry32(9100 + 10 * rep + inj), g = () => { let u = 0, v = 0; while (!u) u = rnd(); while (!v) v = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
      // a Galactic foreground with structure on 4-12 deg scales: 8 sin(b) plus 60 Gaussian patches of +-15 rad/m^2
      const blobs = Array.from({ length: 60 }, () => ({ v: unit(360 * rnd(), Math.asin(2 * rnd() - 1) / D2R), w: (4 + 8 * rnd()) * D2R, A: 30 * (rnd() - 0.5) }));
      const src = [], N = Math.round(3.7 * 41253);
      for (let n = 0; n < N; n++) { const ra = 360 * rnd(), dec = Math.asin(2 * rnd() - 1) / D2R; if (dec > 49) continue; const [l, b] = toGal(ra, dec);
        if (Math.abs(b) < CFG.bMin || inZone(l, b)) continue; const v = unit(ra, dec);
        let fg = 8 * Math.sin(b * D2R); for (const q of blobs) { const th = Math.acos(Math.min(1, dot(v, q.v))); if (th < 4 * q.w) fg += q.A * Math.exp(-th * th / (2 * q.w * q.w)); }
        let z = g(), c2 = 0; for (let k = 0; k < 4; k++) { const y = g(); c2 += y * y; }
        src.push({ ra, dec, l, b, v, rm: fg + 8.4 / 1.12 * z / Math.sqrt(c2 / 4) }); }
      if (inj) { const clouds = cloudsIn.map(withEq), grid = makeGrid(src), { cls, onK } = classify(src, grid, clouds), off = clouds.map(() => inj * g());
        for (let i = 0; i < src.length; i++) if (cls[i] === 1) src[i].rm += off[onK[i]]; }
      const R = run(cloudsIn, src, () => {}, nNull), A = R.sets.all;
      res.push({ injected_sigma: inj, rep, nOn: A.nOn, nCtrl: A.nCtrl, E: A.E, null_mean: A.null_mean, null_sd: A.null_sd, t: A.t, decision: R.decision,
                 sigma_c: R.bounds.sigma_c, sigma_c_upper95: R.bounds.sigma_c_upper95, ms_t: R.sets.ms.t, edge_t: R.sets.edge.t });
    }
    return res;
  }

  const api = { CFG, run, evaluate, classify, decide, clouds, sources, prepare, synthetic, msFrame, inZone, toGal, fromGal, makeGrid, withEq };
  if (typeof window !== 'undefined') window.__hvc = api;
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
})();
