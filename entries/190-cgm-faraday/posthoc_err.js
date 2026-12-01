// Entry 190, after the frozen result: are the northern sight lines near galaxies worse measured?  Post hoc; nothing here changes
// the decision of section 190.  The northern excess (posthoc_north.js, posthoc_dist.js) could be spurious polarized components near
// bright galaxies, more likely at the low elevation at which ASKAP sees the north.  Such components would carry larger RM errors.
// So: the median RM error of the sight lines within 100 kpc and of those at 100-1000 kpc, in each hemisphere (all galaxies and the
// minor axis); and E for the well-measured sight lines only (merged error <= 1.5 rad/m^2; the median is 1.78) and for the rest,
// each with its own null from the frozen run's 200 rotations.
// Runs in a Web Worker after cgm.js: self.window = self; <cgm.js>; <posthoc_err.js>; then self.__err(G, S).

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
  for (const h in HEMI) for (const ax of ['minor', 'all']) for (const eq of ['lowErr', 'highErr'])
    SETS.push({ key: h + '_' + ax + '_' + eq, lo: 0, hi: 100, sel: (g, a, s) => HEMI[h](g) && AX[ax](g, a) && (eq === 'lowErr' ? s.e <= 1.5 : s.e > 1.5) });
  function statAll(src, gals, best) {
    const acc = SETS.map(() => ({ inn: [], bins: Array.from({ length: 9 }, () => []) }));
    src.forEach((s, n) => { const a = best[n]; if (a.k < 0 || a.b >= 1000) return; const g = gals[a.k], x = Math.abs(s.rrm);
      SETS.forEach((S, j) => { if (!S.sel(g, a, s)) return; if (a.b >= S.lo && a.b < S.hi) acc[j].inn.push(x); else if (a.b >= 100) acc[j].bins[Math.min(8, Math.floor((a.b - 100) / 100))].push(x); }); });
    return acc.map(A => { const meds = A.bins.map(median).filter(isFinite), bg = meds.reduce((p, x) => p + x, 0) / meds.length;
      return { nIn: A.inn.length, medIn: median(A.inn), bg, E: median(A.inn) - bg }; });
  }
  function err(G, S) {
    const src = C.prepareSources(S), grid = C.makeGrid(src), best = C.assign(src, G, grid);
    const real = statAll(src, G, best);
    const rnd = mulberry32(CFG.seed), nulls = SETS.map(() => []);
    for (let r = 0; r < CFG.nNull; r++) { const dl = 10 + 340 * rnd();
      const gr = G.map(g => { const [ra, dec] = C.fromGal((g.l + dl) % 360, g.b); return Object.assign({}, g, { ra, dec }); });
      const st = statAll(src, gr, C.assign(src, gr, grid)); st.forEach((x, j) => nulls[j].push(x.E)); }
    const out = { errors: {}, sets: {} };
    for (const h in HEMI) for (const ax of ['minor', 'all']) { const ein = [], eout = [];
      src.forEach((s, n) => { const a = best[n]; if (a.k < 0 || a.b >= 1000) return; const g = G[a.k]; if (!(HEMI[h](g) && AX[ax](g, a))) return;
        (a.b < 100 ? ein : eout).push(s.e); });
      out.errors[h + '_' + ax] = { n_in: ein.length, median_e_in: median(ein), n_out: eout.length, median_e_out: median(eout) }; }
    SETS.forEach((S, j) => { const N = msd(nulls[j]); out.sets[S.key] = Object.assign({}, real[j], { null_mean: N.mean, null_sd: N.sd, t: (real[j].E - N.mean) / N.sd }); });
    return out;
  }
  self.__err = err;
})();
