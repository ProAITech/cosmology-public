// Entry 192, after the frozen result: the shape of the null.  Post hoc; nothing here changes the decision of section 192.
// The frozen run's null scatter (7.3 rad/m^2) was five to seven times the synthetic skies'.  This recomputes the same 200 rotated
// configurations (same seed and angles as bridge.js run) and keeps each one's D, so the empirical rank of the real D, a robust
// width (1.4826 MAD), and the longitude of each rotated strip's centre can be reported.
// Runs after bridge.js in the same page or worker: self.__nullShape(S).

(function () {
  const B = self.__bridge, CFG = B.CFG;
  function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  function median(a) { const s = Float64Array.from(a).sort(); const n = s.length; return n % 2 ? s[(n - 1) >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }
  self.__nullShape = function (S) {
    const real = B.statistic(S, 0), rnd = mulberry32(CFG.seed), rows = [];
    for (let k = 0; k < CFG.nNull; k++) { const dl = CFG.dl[0] + (CFG.dl[1] - CFG.dl[0]) * rnd(); const z = B.statistic(S, dl);
      rows.push({ dl: +dl.toFixed(2), l_centre: +(((291.6 + dl) % 360)).toFixed(1), D: z.D, nUsed: z.nUsed }); }
    const D = rows.map(r => r.D).filter(isFinite), med = median(D), mad = 1.4826 * median(D.map(x => Math.abs(x - med)));
    const below = D.filter(x => x <= real.D).length;
    return { real_D: real.D, n: D.length, null_median: med, null_robust_sd: mad, t_robust: (real.D - med) / mad,
             rank_fraction_le_real: below / D.length, p_one_sided: (below + 1) / (D.length + 1),
             quantiles: [0.025, 0.16, 0.5, 0.84, 0.975].map(q => { const s = Float64Array.from(D).sort(); return s[Math.min(s.length - 1, Math.floor(q * s.length))]; }),
             rows };
  };
})();
