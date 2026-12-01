// Entry 190, after the frozen result: are there extra sources near northern galaxies?  Post hoc; nothing here changes the
// decision of section 190.  The northern excess of |RRM| (posthoc_north.js, posthoc_err.js) sits in the less-well-measured
// sources.  If bright nearby galaxies leave spurious faint polarized components in SPICE-RACS (sidelobes, or their own diffuse
// emission broken into components), those would add sources near the galaxies, most of them poorly measured, with random RMs.
// Magnetized gas around the galaxies would change the rotation of background sources but not their number.
// So: the number of sources within 100 kpc of a galaxy (each source assigned to the galaxy of smallest b, as in cgm.js), for each
// hemisphere and each error class (merged RM error <= 1.5 or > 1.5 rad/m^2), against the frozen run's 200 rotations of the galaxy
// list.  Also the median |RRM| of the two classes inside 100 kpc and in the 100-1000 kpc background, for the record.
// Runs in a Web Worker after cgm.js: self.window = self; <cgm.js>; <posthoc_counts.js>; then self.__counts(G, S).

(function () {
  const C = self.__cgm, CFG = C.CFG;
  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  function median(a) { if (!a.length) return NaN; const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  const msd = a => { const m = a.reduce((p, x) => p + x, 0) / a.length; return { mean: m, sd: Math.sqrt(a.reduce((p, x) => p + (x - m) * (x - m), 0) / (a.length - 1)) }; };
  const KEYS = ['north_low', 'north_high', 'south_low', 'south_high'];
  const key = (g, s) => (g.dec >= 0 ? 'north' : 'south') + '_' + (s.e <= 1.5 ? 'low' : 'high');
  function count(src, gals, best) {
    const n = Object.fromEntries(KEYS.map(k => [k, 0]));
    src.forEach((s, i) => { const a = best[i]; if (a.k < 0 || a.b >= 100) return; n[key(gals[a.k], s)]++; });
    return n;
  }
  function counts(G, S) {
    const src = C.prepareSources(S), grid = C.makeGrid(src), best = C.assign(src, G, grid);
    const real = count(src, G, best);
    const med = {};
    for (const k of KEYS) { const inn = [], out = [];
      src.forEach((s, i) => { const a = best[i]; if (a.k < 0 || a.b >= 1000 || key(G[a.k], s) !== k) return; (a.b < 100 ? inn : out).push(Math.abs(s.rrm)); });
      med[k] = { n_in: inn.length, median_abs_rrm_in: median(inn), n_out: out.length, median_abs_rrm_out: median(out) }; }
    const rnd = mulberry32(CFG.seed), nulls = Object.fromEntries(KEYS.map(k => [k, []]));
    for (let r = 0; r < CFG.nNull; r++) { const dl = 10 + 340 * rnd();
      const gr = G.map(g => { const [ra, dec] = C.fromGal((g.l + dl) % 360, g.b); return Object.assign({}, g, { ra, dec }); });
      const c = count(src, gr, C.assign(src, gr, grid)); for (const k of KEYS) nulls[k].push(c[k]); }
    const out = { sets: {}, medians: med };
    for (const k of KEYS) { const N = msd(nulls[k]); out.sets[k] = { n: real[k], null_mean: N.mean, null_sd: N.sd, ratio: real[k] / N.mean, t: (real[k] - N.mean) / N.sd }; }
    return out;
  }
  self.__counts = counts;
})();
