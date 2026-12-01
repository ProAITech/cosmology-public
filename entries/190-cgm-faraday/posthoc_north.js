// Entry 190, after the frozen result: why does the north differ?  Post hoc; nothing here changes the decision of section 190.
// posthoc.js found the minor-axis excess at +1.26 rad/m^2 (t = +3.1) for galaxies north of the equator, against -0.80
// (t = -0.9) in the south.  If the northern excess is gas around the galaxies, it should be on the minor axis only; if it is the
// environment (the Virgo cluster's gas raises the RM scatter, Entries 176-180), it should appear on the major axis and around all
// galaxies too, and go away without Virgo.
// Runs in a Web Worker after cgm.js: self.window = self; <cgm.js>; <posthoc_north.js>; then self.__north(G, S).
// For each hemisphere (galaxy Dec >= 0 or < 0, as placed; in the null, as rotated), with and without the galaxies within 6 deg
// of M87 (RA 187.706, Dec +12.391; the flag travels with the galaxy in the null): E for the minor axis, the major axis and all
// galaxies, each with its own null from the frozen run's 200 rotations.  And the galaxies behind the northern minor-axis sight
// lines within 100 kpc, with the median |RRM| of each.

(function () {
  const C = self.__cgm, CFG = C.CFG, D2R = Math.PI / 180;
  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  function median(a) { if (!a.length) return NaN; const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  const msd = a => { const ok = a.filter(isFinite), m = ok.reduce((p, x) => p + x, 0) / ok.length;
    return { n: ok.length, mean: m, sd: Math.sqrt(ok.reduce((p, x) => p + (x - m) * (x - m), 0) / (ok.length - 1)) }; };
  const unit = (ra, dec) => [Math.cos(dec * D2R) * Math.cos(ra * D2R), Math.cos(dec * D2R) * Math.sin(ra * D2R), Math.sin(dec * D2R)];
  const M87 = unit(187.706, 12.391);
  const inc = (g, a) => g.i >= CFG.iMin && isFinite(a.phi);
  const AX = { minor: (g, a) => inc(g, a) && a.phi < CFG.phiMax, major: (g, a) => inc(g, a) && a.phi >= CFG.phiMax, all: () => true };
  const HEMI = { north: g => g.dec >= 0, south: g => g.dec < 0 };
  const SETS = [];
  for (const h in HEMI) for (const ax in AX) for (const nv of [false, true])
    SETS.push({ key: h + '_' + ax + (nv ? '_noVirgo' : ''), sel: (g, a) => HEMI[h](g) && (!nv || !g.virgo) && AX[ax](g, a) });
  function statAll(src, gals, best) {
    const acc = SETS.map(() => ({ inn: [], bins: Array.from({ length: 9 }, () => []) }));
    src.forEach((s, n) => { const a = best[n]; if (a.k < 0 || a.b >= 1000) return; const g = gals[a.k], x = Math.abs(s.rrm);
      SETS.forEach((S, j) => { if (!S.sel(g, a)) return; if (a.b < 100) acc[j].inn.push(x); else acc[j].bins[Math.min(8, Math.floor((a.b - 100) / 100))].push(x); }); });
    return acc.map(A => { const meds = A.bins.map(median).filter(isFinite), bg = meds.reduce((p, x) => p + x, 0) / meds.length;
      return { nIn: A.inn.length, medIn: median(A.inn), bg, E: median(A.inn) - bg }; });
  }
  function north(G0, S) {
    const G = G0.map(g => Object.assign({}, g, { virgo: Math.acos(Math.min(1, unit(g.ra, g.dec).reduce((p, x, i) => p + x * M87[i], 0))) / D2R < 6 }));
    const src = C.prepareSources(S), grid = C.makeGrid(src), best = C.assign(src, G, grid);
    const real = statAll(src, G, best);
    const rnd = mulberry32(CFG.seed), nulls = SETS.map(() => []);
    for (let r = 0; r < CFG.nNull; r++) { const dl = 10 + 340 * rnd();
      const gr = G.map(g => { const [ra, dec] = C.fromGal((g.l + dl) % 360, g.b); return Object.assign({}, g, { ra, dec }); });
      const st = statAll(src, gr, C.assign(src, gr, grid)); st.forEach((x, j) => nulls[j].push(x.E)); }
    const out = { virgo_galaxies: G.filter(g => g.virgo).length, sets: {} };
    SETS.forEach((S, j) => { const N = msd(nulls[j]); out.sets[S.key] = Object.assign({}, real[j], { null_mean: N.mean, null_sd: N.sd, t: (real[j].E - N.mean) / N.sd }); });
    // galaxies behind the northern minor-axis sight lines within 100 kpc
    const per = new Map();
    src.forEach((s, n) => { const a = best[n]; if (a.k < 0 || a.b >= 100) return; const g = G[a.k]; if (!(g.dec >= 0 && AX.minor(g, a))) return;
      if (!per.has(a.k)) per.set(a.k, []); per.get(a.k).push(Math.abs(s.rrm)); });
    out.north_minor_galaxies = [...per.entries()].sort((x, y) => y[1].length - x[1].length)
      .map(([k, v]) => ({ name: G[k].name.replace(/\s+/g, ' '), d: +G[k].d.toFixed(1), virgo: G[k].virgo, n: v.length, med: +median(v).toFixed(2) }));
    return out;
  }
  self.__north = north;
})();
