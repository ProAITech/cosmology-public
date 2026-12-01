// Entry 190, after the frozen result: is the northern excess a matter of distance, of the inner disc, or of declination?
// Post hoc; nothing here changes the decision of section 190.  posthoc_north.js found the excess around northern galaxies of all
// orientations (t = +4.0 for all galaxies, +3.3 without Virgo) and nothing in the south.  The southern minor-axis sample is
// dominated by the Sculptor group at 2-4 Mpc, where 100 kpc is 1.4-2.9 deg and the 3-deg local median could absorb a halo RM
// that is coherent over the halo; the northern contributors are mostly 8-15 Mpc away.  So: each hemisphere split at 8 Mpc
// (minor axis and all galaxies); the northern all-galaxy sample with the inner zone cut at 30 kpc (0-30 and 30-100 kpc, the first
// holding most sight lines that could cross a galaxy's own disc); and the northern galaxies split at Dec +20.  Each with its own
// null from the frozen run's 200 rotations (distance and the inner zone travel with the galaxy; hemisphere and Dec as rotated).
// Runs in a Web Worker after cgm.js: self.window = self; <cgm.js>; <posthoc_dist.js>; then self.__dist(G, S).

(function () {
  const C = self.__cgm, CFG = C.CFG, D2R = Math.PI / 180;
  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  function median(a) { if (!a.length) return NaN; const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  const msd = a => { const ok = a.filter(isFinite), m = ok.reduce((p, x) => p + x, 0) / ok.length;
    return { n: ok.length, mean: m, sd: Math.sqrt(ok.reduce((p, x) => p + (x - m) * (x - m), 0) / (ok.length - 1)) }; };
  const inc = (g, a) => g.i >= CFG.iMin && isFinite(a.phi);
  const AX = { minor: (g, a) => inc(g, a) && a.phi < CFG.phiMax, major: (g, a) => inc(g, a) && a.phi >= CFG.phiMax, all: () => true };
  const HEMI = { north: g => g.dec >= 0, south: g => g.dec < 0 };
  const SETS = [];
  for (const h in HEMI) for (const dc of ['near', 'far']) for (const ax of ['minor', 'all'])
    SETS.push({ key: h + '_' + dc + '_' + ax, lo: 0, hi: 100, sel: (g, a) => HEMI[h](g) && (dc === 'near' ? g.d < 8 : g.d >= 8) && AX[ax](g, a) });
  SETS.push({ key: 'north_all_b0_30', lo: 0, hi: 30, sel: (g, a) => g.dec >= 0 });
  SETS.push({ key: 'north_all_b30_100', lo: 30, hi: 100, sel: (g, a) => g.dec >= 0 });
  SETS.push({ key: 'north_all_dec0_20', lo: 0, hi: 100, sel: (g, a) => g.dec >= 0 && g.dec < 20 });
  SETS.push({ key: 'north_all_dec20_45', lo: 0, hi: 100, sel: (g, a) => g.dec >= 20 });
  function statAll(src, gals, best) {
    const acc = SETS.map(() => ({ inn: [], bins: Array.from({ length: 9 }, () => []) }));
    src.forEach((s, n) => { const a = best[n]; if (a.k < 0 || a.b >= 1000) return; const g = gals[a.k], x = Math.abs(s.rrm);
      SETS.forEach((S, j) => { if (!S.sel(g, a)) return; if (a.b >= S.lo && a.b < S.hi) acc[j].inn.push(x); else if (a.b >= 100) acc[j].bins[Math.min(8, Math.floor((a.b - 100) / 100))].push(x); }); });
    return acc.map(A => { const meds = A.bins.map(median).filter(isFinite), bg = meds.reduce((p, x) => p + x, 0) / meds.length;
      return { nIn: A.inn.length, medIn: median(A.inn), bg, E: median(A.inn) - bg }; });
  }
  function dist(G0, S) {
    const G = G0;
    const src = C.prepareSources(S), grid = C.makeGrid(src), best = C.assign(src, G, grid);
    const real = statAll(src, G, best);
    const rnd = mulberry32(CFG.seed), nulls = SETS.map(() => []);
    for (let r = 0; r < CFG.nNull; r++) { const dl = 10 + 340 * rnd();
      const gr = G.map(g => { const [ra, dec] = C.fromGal((g.l + dl) % 360, g.b); return Object.assign({}, g, { ra, dec }); });
      const st = statAll(src, gr, C.assign(src, gr, grid)); st.forEach((x, j) => nulls[j].push(x.E)); }
    const out = { near_galaxies: G.filter(g => g.d < 8).length, sets: {} };
    SETS.forEach((S, j) => { const N = msd(nulls[j]); out.sets[S.key] = Object.assign({}, real[j], { null_mean: N.mean, null_sd: N.sd, t: (real[j].E - N.mean) / N.sd }); });
    return out;
  }
  self.__dist = dist;
})();
