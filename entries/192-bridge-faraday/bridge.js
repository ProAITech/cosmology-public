// Entry 192: is the Magellanic Bridge's coherent field (Kaczmarek et al. 2017) seen in SPICE-RACS DR2?  A replication fixed in
// advance.  The rule is frozen in Workbench section 192 before any SPICE-RACS rotation measure near the Bridge is examined.
// (Entry 191 read SPICE-RACS over the whole sky but dropped every source in the Magellanic zone, which contains the Bridge,
// before computing anything; nothing it reports depends on a source in the Bridge.)
//
// The claim.  Kaczmarek et al. (2017, MNRAS 467, 1776; arXiv:1701.05962): 167 polarized sources at 1.3-3.1 GHz (ATCA).  Faraday
// depths on the Bridge differ from those off it (Anderson-Darling, 99.992%); after a tilted-plane Galactic foreground fitted to 43
// off-Bridge sources, the Bridge adds a negative rotation, a coherent field of about 0.3 uG pointing away from us.  The median in
// the 'Wing' region near the SMC is about -7 rad/m^2; the 'Join' region's mean is more than three times the -4 they expected there.
//
// This test.
//   Frame      the great circle through the SMC (l, b = 302.80, -44.30) and the LMC (280.47, -32.75).  For a source, x = signed
//              angle from the circle (deg) and s = angle along it from the SMC towards the LMC (deg; the LMC is at s = 21.1).
//   On strip   0 < s < s_LMC, |x| <= 2.5 deg, more than 2.5 deg from the SMC centre and more than 7 deg from the LMC centre.
//   Off bands  3.5 <= |x| <= 8 deg, s within the range of the on strip, outside the same two circles.
//   Sources    SPICE-RACS DR2 (VizieR J/other/PASA/43.89/srdr2) as in Entries 190 and 191: Flag5-Flag8 all 0, finite RM,
//              e_RM > 0, rows merged per SourceID by inverse-variance weights; |b| >= 20 deg.
//   Foreground for each on source, the median RM of the off sources within 5 deg (at least 10, else the source is dropped).
//              Residual r = RM - foreground.  (Chosen before freezing on synthetic skies, where it gave a null scatter of 1.0-1.5
//              rad/m^2 against 1.8-2.9 for the paper's plane fitted to off bands at 5-12 deg.)
//   Statistic  D = median r of the on sources.
//   Null       the whole configuration (both centres, so the frame, strip, bands and circles) turned in Galactic longitude by 200
//              angles drawn uniformly in 45-315 deg (seed 20261192), keeping latitudes; D recomputed.  t = (D - null mean)/null sd.
//   Decision   fewer than 50 on sources with a foreground, or 100 off sources: not tested.  t <= -3: seen with the claimed sign (a field pointing away);
//              of the claimed size if |D - mean + 7| <= 2 sd.  t >= +3: seen, opposite sign.  |t| < 2 and D - mean - 3 sd > -7:
//              not seen, the claimed -7 rad/m^2 excluded at 3 sd.  Otherwise unresolved.
//   Reported, not deciding: D for the SMC half (s below the strip's midpoint) and the LMC half; for |x| <= 1.5 deg; the mean
//              residual; and D_plane, the paper's method: a plane RM = a + b s + c x fitted by least squares to all off sources,
//              refitted three times after dropping sources more than 3 MAD-sigma from it.  Each against the same rotations.
//
// Browser use, on a vizier.cfa.harvard.edu tab, after pasting this file:
//   const S = __bridge.prepare(await __bridge.sources()); const R = __bridge.run(S);
// Node check (synthetic sky, no catalogue read): node entries/192-bridge-faraday/bridge.js synthetic

(function () {
  const D2R = Math.PI / 180;
  const CFG = { smc: [302.80, -44.30], lmc: [280.47, -32.75], xOn: 2.5, xOff: [3.5, 8], fgR: 5, fgMin: 10, rSmc: 2.5, rLmc: 7, bMin: 20, clip: 3, iter: 3,
                nNull: 200, dl: [45, 315], seed: 20261192, minOn: 50, minOff: 100, claim: -7 };
  const MG = [[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]];

  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  const unit = (lon, lat) => [Math.cos(lat * D2R) * Math.cos(lon * D2R), Math.cos(lat * D2R) * Math.sin(lon * D2R), Math.sin(lat * D2R)];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = a => { const n = Math.hypot(...a); return a.map(v => v / n); };
  function toGal(ra, dec) { const v = unit(ra, dec), g = MG.map(r => r[0] * v[0] + r[1] * v[1] + r[2] * v[2]);
    return [((Math.atan2(g[1], g[0]) / D2R) + 360) % 360, Math.asin(Math.max(-1, Math.min(1, g[2]))) / D2R]; }
  function median(a) { if (!a.length) return NaN; const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  function msd(a) { const ok = a.filter(isFinite); const m = ok.reduce((p, x) => p + x, 0) / ok.length;
    return { n: ok.length, mean: m, sd: Math.sqrt(ok.reduce((p, x) => p + (x - m) * (x - m), 0) / (ok.length - 1)) }; }

  // the configuration turned by dl in Galactic longitude
  function frame(dl) {
    const S = unit(CFG.smc[0] + dl, CFG.smc[1]), L = unit(CFG.lmc[0] + dl, CFG.lmc[1]);
    const P = norm(cross(S, L)), T = cross(P, S), sL = Math.atan2(dot(L, T), dot(L, S)) / D2R;
    return { S, L, P, T, sL, cS: Math.cos(CFG.rSmc * D2R), cL: Math.cos(CFG.rLmc * D2R) };
  }
  // classify every source: 1 on, 2 off, 0 neither; with s, x
  function place(src, F) {
    const n = src.length, cls = new Uint8Array(n), s = new Float64Array(n), x = new Float64Array(n);
    for (let i = 0; i < n; i++) { const v = src[i].v;
      if (dot(v, F.S) > F.cS || dot(v, F.L) > F.cL) continue;            // inside a Cloud's circle
      const xi = Math.asin(Math.max(-1, Math.min(1, dot(v, F.P)))) / D2R, si = Math.atan2(dot(v, F.T), dot(v, F.S)) / D2R;
      s[i] = si; x[i] = xi;
      if (si <= 0 || si >= F.sL) continue;
      const ax = Math.abs(xi);
      if (ax <= CFG.xOn) cls[i] = 1; else if (ax >= CFG.xOff[0] && ax <= CFG.xOff[1]) cls[i] = 2; }
    // off bands only where the on strip has sources (its s range)
    let lo = Infinity, hi = -Infinity; for (let i = 0; i < n; i++) if (cls[i] === 1) { if (s[i] < lo) lo = s[i]; if (s[i] > hi) hi = s[i]; }
    for (let i = 0; i < n; i++) if (cls[i] === 2 && (s[i] < lo || s[i] > hi)) cls[i] = 0;
    return { cls, s, x, lo, hi };
  }
  // least-squares plane rm = a + b s + c x with MAD clipping
  function plane(idx, src, s, x) {
    let use = idx.slice(), coef = [NaN, NaN, NaN], sig = NaN;
    for (let it = 0; it <= CFG.iter; it++) {
      const A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], y = [0, 0, 0];
      for (const i of use) { const f = [1, s[i], x[i]]; for (let p = 0; p < 3; p++) { y[p] += f[p] * src[i].rm; for (let q = 0; q < 3; q++) A[p][q] += f[p] * f[q]; } }
      coef = solve3(A, y);
      const res = idx.map(i => src[i].rm - (coef[0] + coef[1] * s[i] + coef[2] * x[i]));
      const med = median(res); sig = 1.4826 * median(res.map(r => Math.abs(r - med)));
      if (it < CFG.iter) use = idx.filter((i, k) => Math.abs(res[k] - med) <= CFG.clip * sig);
    }
    return { coef, sig, nUsed: use.length };
  }
  function solve3(A, y) { const M = A.map((r, i) => r.concat([y[i]]));
    for (let c = 0; c < 3; c++) { let p = c; for (let r = c + 1; r < 3; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r; [M[c], M[p]] = [M[p], M[c]];
      for (let r = 0; r < 3; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = c; k < 4; k++) M[r][k] -= f * M[c][k]; } }
    return [0, 1, 2].map(i => M[i][3] / M[i][i]); }

  function statistic(src, dl) {
    const F = frame(dl), { cls, s, x, lo, hi } = place(src, F);
    const on = [], off = []; for (let i = 0; i < src.length; i++) { if (cls[i] === 1) on.push(i); else if (cls[i] === 2) off.push(i); }
    const out = { nOn: on.length, nOff: off.length, sRange: [lo, hi] };
    const blank = { D: NaN, D_smc: NaN, D_lmc: NaN, D_narrow: NaN, mean: NaN, D_plane: NaN };
    if (on.length < 3 || off.length < 10) return Object.assign(out, blank);
    const c = Math.cos(CFG.fgR * D2R), use = [], R = [];
    for (const i of on) { const v = []; for (const j of off) if (dot(src[i].v, src[j].v) >= c) v.push(src[j].rm);
      if (v.length >= CFG.fgMin) { use.push(i); R.push(src[i].rm - median(v)); } }
    if (!use.length) return Object.assign(out, blank);
    const mid = 0.5 * (lo + hi), pick = f => R.filter((r, k) => f(use[k]));
    const P = plane(off, src, s, x), Rp = on.map(i => src[i].rm - (P.coef[0] + P.coef[1] * s[i] + P.coef[2] * x[i]));
    return Object.assign(out, { nUsed: use.length, D: median(R), D_smc: median(pick(i => s[i] < mid)), D_lmc: median(pick(i => s[i] >= mid)),
      D_narrow: median(pick(i => Math.abs(x[i]) <= 1.5)), mean: R.reduce((p, v) => p + v, 0) / R.length,
      n_smc: pick(i => s[i] < mid).length, n_narrow: pick(i => Math.abs(x[i]) <= 1.5).length,
      D_plane: median(Rp), plane: P.coef, plane_sigma: P.sig, plane_used: P.nUsed });
  }
  function run(src, log, nNull) {
    log = log || (s => console.log(s)); nNull = nNull || CFG.nNull;
    const real = statistic(src, 0); log('real: ' + JSON.stringify({ nOn: real.nOn, nOff: real.nOff, D: real.D }));
    const rnd = mulberry32(CFG.seed), nulls = [];
    for (let k = 0; k < nNull; k++) nulls.push(statistic(src, CFG.dl[0] + (CFG.dl[1] - CFG.dl[0]) * rnd()));
    const out = { real, nNull, null: {} };
    for (const key of ['D', 'D_smc', 'D_lmc', 'D_narrow', 'mean', 'D_plane']) { const m = msd(nulls.map(z => z[key])); out.null[key] = m; out['t_' + key] = (real[key] - m.mean) / m.sd; }
    out.null.nOn = msd(nulls.map(z => z.nOn));
    out.decision = decide(out); log('decision: ' + out.decision + ' t ' + out.t_D.toFixed(2));
    return out;
  }
  function decide(out) {
    const R = out.real, N = out.null.D, ex = R.D - N.mean;
    out.excess = ex; out.excess_sd = N.sd; out.tension_with_claim = (ex - CFG.claim) / N.sd;
    if (!(R.nUsed >= CFG.minOn) || R.nOff < CFG.minOff) return 'not tested (too few sources on the strip or in the off bands)';
    if (out.t_D <= -3) return Math.abs(ex - CFG.claim) <= 2 * N.sd ? 'seen, with the claimed sign and size: a field pointing away from us'
                                                                   : 'seen, with the claimed sign but not the claimed size';
    if (out.t_D >= 3) return 'seen, with the opposite sign';
    if (Math.abs(out.t_D) < 2 && ex - 3 * N.sd > CFG.claim) return 'not seen: the claimed -7 rad/m^2 is excluded at 3 sd';
    return 'unresolved';
  }

  // ---------------------------------------------------------------- data (browser, VizieR CfA mirror), as in Entries 190 and 191
  async function tsv(src, cols, extra) {
    const url = '/viz-bin/asu-tsv?-source=' + encodeURIComponent(src) + '&-out.max=unlimited&-oc.form=dec&-out=' + cols.join(',') + (extra || '');
    const t = await (await fetch(url)).text();
    const L = t.split('\n').filter(l => l && !l.startsWith('#')); const H = L[0].split('\t').map(h => h.trim());
    return L.slice(3).map(l => { const v = l.split('\t'), o = {}; H.forEach((h, i) => o[h] = (v[i] || '').trim()); return o; });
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
    for (const [sid, s] of by) { const [l, b] = toGal(s.ra, s.dec); if (Math.abs(b) < CFG.bMin) continue;
      src.push({ sid, l, b, rm: s.swx / s.sw, e: 1 / Math.sqrt(s.sw), v: unit(l, b) }); }      // v in Galactic coordinates
    return src;
  }

  // ---------------------------------------------------------------- synthetic check (Node): no catalogue read
  function synthetic(inject, seed) {
    const rnd = mulberry32(seed || 77), g = () => { let u = 0, v = 0; while (!u) u = rnd(); while (!v) v = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
    const blobs = Array.from({ length: 80 }, () => ({ v: unit(360 * rnd(), Math.asin(2 * rnd() - 1) / D2R), w: (3 + 9 * rnd()) * D2R, A: 30 * (rnd() - 0.5) }));
    const src = [], N = Math.round(4 * 41253), F = frame(0);
    for (let n = 0; n < N; n++) { const l = 360 * rnd(), b = Math.asin(2 * rnd() - 1) / D2R; if (Math.abs(b) < CFG.bMin) continue; const v = unit(l, b);
      let fg = 10 * Math.sin(b * D2R) + 0.3 * (l - 180) * Math.cos(b * D2R) / 10; for (const q of blobs) { const th = Math.acos(Math.min(1, dot(v, q.v))); if (th < 4 * q.w) fg += q.A * Math.exp(-th * th / (2 * q.w * q.w)); }
      src.push({ l, b, v, rm: fg + 7.5 * g() }); }
    if (inject) { const { cls } = place(src, F); src.forEach((p, i) => { if (cls[i] === 1) p.rm += inject; }); }
    return src;
  }

  const api = { CFG, frame, place, plane, statistic, run, decide, sources, prepare, synthetic, toGal };
  if (typeof window !== 'undefined') window.__bridge = api;
  if (typeof module !== 'undefined' && module.exports) { module.exports = api;
    if (require.main === module && process.argv[2] === 'synthetic') {
      const res = []; for (const inj of [0, -7]) for (const seed of [77, 78, 79, 80]) { const R = run(synthetic(inj, seed), () => {}, 100);
        res.push({ injected: inj, seed, nOn: R.real.nOn, nUsed: R.real.nUsed, nOff: R.real.nOff, D: R.real.D, null_mean: R.null.D.mean, null_sd: R.null.D.sd, t: R.t_D, decision: R.decision, t_plane: R.t_D_plane });
        console.log(JSON.stringify(res[res.length - 1])); }
      require('fs').writeFileSync(require('path').join(__dirname, 'synthetic.json'), JSON.stringify({ note: 'synthetic skies (4 sources per square degree, |b| >= 20, smooth gradient plus 80 patches of +-15 rad/m^2 3-12 deg across, Gaussian scatter 7.5 rad/m^2); 100 null rotations each; no catalogue read', runs: res }, null, 1)); } }
})();
