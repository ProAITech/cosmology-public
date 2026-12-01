// Entry 190, after the frozen result: post hoc checks.  Nothing here changes the decision of Workbench section 190.
// Runs in a Web Worker after cgm.js, on the same galaxies (G) and SPICE-RACS rows (S) as the frozen run:
//   self.window = self; <cgm.js>; <posthoc.js>; then self.__posthoc(G, S).
// (a) galaxies north of the equator only (the sky Heesen et al. used; some galaxies will be theirs), with its own null;
// (b) the minor-axis sample at b < 50 kpc instead of 100, with its own null;
// (c) how many galaxies the minor-axis sight lines within 100 kpc come from;
// (d) the extra RM dispersion the data allow: a Gaussian RM of rms s added to each minor-axis sight line within 100 kpc
//     (40 draws for each s), E recomputed with the background unchanged.  The 95% upper limit is the s at which the mean E
//     reaches E_obs + 1.645 null sd.  For comparison, the published medians (7.8 against 4.1 rad/m^2 at 144 MHz) correspond to
//     s = 9.84 rad/m^2 if both distributions are Gaussian (median |x| = 0.6745 sigma); E at that s is reported too.
// The null rotations use the frozen run's seed, so they are the same 200 angles.

(function () {
  const C = self.__cgm, CFG = C.CFG;
  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  function median(a) { if (!a.length) return NaN; const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  const minor = (g, a) => g.i >= CFG.iMin && isFinite(a.phi) && a.phi < CFG.phiMax;
  const north = (g, a) => g.dec >= 0 && minor(g, a);
  // inner sample b < bIn; background as frozen (nine 100-kpc bins, 100-1000 kpc)
  function stat(src, gals, best, sel, bIn) {
    const inn = [], ks = [], bins = Array.from({ length: 9 }, () => []);
    src.forEach((s, n) => { const a = best[n]; if (a.k < 0) return; const g = gals[a.k]; if (!sel(g, a)) return; const x = Math.abs(s.rrm);
      if (a.b < bIn) { inn.push(x); ks.push(a.k); } if (a.b >= 100 && a.b < 1000) bins[Math.min(8, Math.floor((a.b - 100) / 100))].push(x); });
    const meds = bins.map(median).filter(isFinite), bg = meds.reduce((p, x) => p + x, 0) / meds.length;
    return { nIn: inn.length, medIn: median(inn), bg, E: median(inn) - bg, inVals: inn, ks };
  }
  const msd = a => { const ok = a.filter(isFinite), m = ok.reduce((p, x) => p + x, 0) / ok.length;
    return { n: ok.length, mean: m, sd: Math.sqrt(ok.reduce((p, x) => p + (x - m) * (x - m), 0) / (ok.length - 1)) }; };

  function posthoc(G, S) {
    const src = C.prepareSources(S), grid = C.makeGrid(src), best = C.assign(src, G, grid);
    const out = {};
    const real = { minor100: stat(src, G, best, minor, 100), north100: stat(src, G, best, north, 100), minor50: stat(src, G, best, minor, 50) };
    // (c) galaxies behind the minor-axis sample
    const per = new Map(); real.minor100.ks.forEach(k => per.set(k, (per.get(k) || 0) + 1));
    const top = [...per.entries()].sort((x, y) => y[1] - x[1]).slice(0, 5).map(([k, c]) => ({ name: G[k].name, d: +G[k].d.toFixed(1), n: c }));
    out.galaxies_minor100 = { distinct: per.size, top };
    // nulls for (a) and (b)
    const rnd = mulberry32(CFG.seed), nN = [], n50 = [];
    for (let r = 0; r < CFG.nNull; r++) { const dl = 10 + 340 * rnd();
      const gr = G.map(g => { const [ra, dec] = C.fromGal((g.l + dl) % 360, g.b); return Object.assign({}, g, { ra, dec }); });
      const br = C.assign(src, gr, grid); nN.push(stat(src, gr, br, north, 100).E); n50.push(stat(src, gr, br, minor, 50).E); }
    const NN = msd(nN), N50 = msd(n50);
    out.north100 = { nIn: real.north100.nIn, medIn: real.north100.medIn, bg: real.north100.bg, E: real.north100.E, null: NN, t: (real.north100.E - NN.mean) / NN.sd };
    out.minor50 = { nIn: real.minor50.nIn, medIn: real.minor50.medIn, bg: real.minor50.bg, E: real.minor50.E, null: N50, t: (real.minor50.E - N50.mean) / N50.sd };
    // (d) injection into the real minor-axis sight lines within 100 kpc
    // stat() keeps |RRM|; the injection needs the signed values
    const signed = []; src.forEach((s, n) => { const a = best[n]; if (a.k < 0) return; if (minor(G[a.k], a) && a.b < 100) signed.push(s.rrm); });
    const bg = real.minor100.bg, rg = mulberry32(20261191), gauss = () => { let u = 0, v = 0; while (!u) u = rg(); while (!v) v = rg(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
    const curve = [];
    for (const s of [0, 1, 2, 3, 4, 5, 6, 8, 9.84, 12]) { let acc = 0; for (let d = 0; d < 40; d++) acc += median(signed.map(v => Math.abs(v + s * gauss()))) - bg; curve.push({ s, E: acc / 40 }); }
    out.injection = { n: signed.length, bg, curve };
    return out;
  }
  self.__posthoc = posthoc;
})();
