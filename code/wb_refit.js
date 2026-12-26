// Workbench Entry 114, check of 26 December 2026 (made after the result): decision run B refitted with published stellar masses and a
// velocity scale kappa free to go below 0.95.  The rule for reading it is in Workbench section 114 (dated note, same day).
// Runs in Node.  wide_binaries_model.js and wb_dr4.js's grids are used as committed; only two lines of the model are replaced, in memory:
// the mass table (mode 'pm') and the line that keeps the best kappa (so that the chi^2 of every kappa is kept as well).
// Rows: data/wb-dr4/rows.tsv, written by wb_dr4_fetch.py (Gaia DR4 values of the 49,940 pairs; sizes and checksums in data/wb-dr4/fetch.json).
// Published masses: E. Mamajek's dwarf sequence, version 2022.04.16 (Pecaut & Mamajek 2013, ApJS 208, 9),
//   data/mamajek-dwarfs/EEM_dwarf_UBVIJHK_colors_Teff.txt, 55,680 bytes, sha256 1de2edee...164b7f; columns M_G and Msun, linear in log mass.
//   node code/wb_refit.js one <masses old|pm> <sample 25|50> <R> <mu> <kappa lo> <kappa hi> <step> <dplx> <out.json> [alphas, comma-separated]
//   node code/wb_refit.js all <plan.json> <workers>        (runs the jobs of a plan that have no output yet)
const fs = require('fs'), path = require('path'), crypto = require('crypto'), { spawn } = require('child_process');
const ROOT = path.resolve(__dirname, '..'), rd = f => fs.readFileSync(path.join(ROOT, f), 'utf8');
const MODEL_SHA256 = '8fc27cefe77ac28729e1b7bb98ca9bcc35ee0b907dd200b48268203a601a490e';
function published() {
  let h = null; const r = [];
  for (const l of rd('data/mamajek-dwarfs/EEM_dwarf_UBVIJHK_colors_Teff.txt').split('\n')) {
    if (l.startsWith('#SpT')) { if (h) break; h = l.trim().split(/\s+/); continue; }
    if (!h || !l.trim() || l[0] === '#') continue;
    const p = l.trim().split(/\s+/), g = parseFloat(p[h.indexOf('M_G')]), m = parseFloat(p[h.indexOf('Msun')]);
    if (isFinite(g) && isFinite(m)) r.push([g, m]);
  }
  r.sort((a, b) => a[0] - b[0]);
  const at = x => { for (let i = 0; i < r.length - 1; i++) if (x >= r[i][0] && x <= r[i + 1][0]) { const t = (x - r[i][0]) / (r[i + 1][0] - r[i][0]); return Math.exp(Math.log(r[i][1]) * (1 - t) + Math.log(r[i + 1][1]) * t); } };
  return [[1.0, at(1.0)], ...r.filter(q => q[0] > 1.0 && q[0] < 14.3), [14.3, at(14.3)]];   // same range of absolute G as before
}
// The model's inner loop, written to run about twenty times faster with the same arithmetic: factors that do not depend on the fitted numbers
// are worked out once, sqrt(a^2+b^2) stands for Math.hypot (they can differ in the 16th digit), and the median and 90th percentile are found
// by counting into 4,096 cells and sorting only the cells that hold them, which gives the same order statistics as sorting everything.
// Set WB_SLOW=1 to use the model's own loop.  The 68 chi^2 values of 3 December test it (wb_refit_read.py read).
const FAST = `
  let fx=null; const NC=4096, SCALE=NC/3;
  function prep(){ const s1=new Float64Array(T), ek=new Float64Array(T), a1=new Float64Array(T), b2=new Float64Array(T);
    for(let i=0;i<N;i++) for(let r=0;r<R;r++){ const j=i*R+r, sx=P[i].sx; s1[j]=Math.sqrt(1+0.4*um[j]); ek[j]=Math.exp(zk[j]); a1[j]=sx*g1[j]; b2[j]=(sx*g2[j])**2; }
    fx={s1,ek,a1,b2,off:Float64Array.from(P,p=>2*p.sx*p.sx),lim:Float64Array.from(P,p=>p.vmax+2*p.sx),ivc:Float64Array.from(P,p=>p.vc*KMS),buf:[...cnt].map(c=>new Float32Array(c)),cell:[...cnt].map(()=>new Int32Array(NC+1)),bin:Int32Array.from(bins)}; }
  function evalModel(gi,ai,fc,vk,kap){ if(!fx) prep(); const {s1,ek,a1,b2,off,lim,ivc,buf,cell,bin}=fx, fill=new Int32Array(NB), tail=new Int32Array(NB), v0=vN[ai], bt=B[gi];
    cell.forEach(c=>c.fill(0));
    for(let i=0;i<N;i++){ const b=bin[i], kk=vk/ivc[i], A=buf[b], C=cell[b], bi=bt[i], li=lim[i], oi=off[i]; let f=fill[b], tl=tail[b];
      for(let j=i*R,e=j+R;j<e;j++){ let v=v0[j]*kap*bi;
        if(uc[j]<fc){ v*=s1[j]; const k=kk*ek[j]; v=Math.sqrt(v*v+k*k+2*v*k*pk[j]); }
        const x=v+a1[j], vo=Math.sqrt(x*x+b2[j]); if(vo>li) continue;
        const vt=Math.sqrt(Math.max(vo*vo-oi,0)); if(vt<3){ A[f]=vt; const w=A[f]; f++; C[(w*SCALE)|0]++; if(w>SQ2) tl++; } }
      fill[b]=f; tail[b]=tl; }
    const out=[]; for(let b=0;b<NB;b++){ const n=fill[b], A=buf[b], C=cell[b]; if(!n){ out.push([NaN,NaN,NaN]); continue; }
      const want=[]; for(const p of [0.5,0.9]){ const i=Math.floor(p*(n-1)); want.push(i,Math.min(i+1,n-1)); }
      const at=want.map(i=>{ let c=0,s=0; while(s+C[c]<=i) s+=C[c++]; return [c,i-s]; }), need=[...new Set(at.map(q=>q[0]))], got={}; need.forEach(c=>got[c]=[]);
      const mark=new Uint8Array(NC+1); need.forEach(c=>mark[c]=1); for(let i=0;i<n;i++){ const c=(A[i]*SCALE)|0; if(mark[c]) got[c].push(A[i]); }
      need.forEach(c=>got[c]=Float32Array.from(got[c]).sort()); const v=at.map(([c,i])=>got[c][i]);
      const q=(p,k)=>{ const x=p*(n-1), i=Math.floor(x), f=x-i; return v[k]+(i+1<n?f*(v[k+1]-v[k]):0); }; out.push([q(0.5,0),q(0.9,2),tail[b]/n]); }
    return out; }
`;
function loadModel(masses) {
  let src = rd('code/wide_binaries_model.js');
  if (crypto.createHash('sha256').update(src).digest('hex') !== MODEL_SHA256) throw new Error('model file changed');
  const swap = (a, b) => { if (src.split(a).length !== 2) throw new Error('model line not found once: ' + a.slice(0, 40)); src = src.replace(a, () => b); };
  if (masses === 'pm') { const T = published(), old = src.match(/const MG=\[[^\]]*\], MM=\[[^\]]*\];/)[0]; swap(old, `const MG=${JSON.stringify(T.map(q => q[0]))}, MM=${JSON.stringify(T.map(q => q[1]))};`); }
  swap('if(!best||tot<best.tot) best=', '(out.all=out.all||[]).push([ALPHA[ai],fc,vk,kap,tot]); if(!best||tot<best.tot) best=');
  if (!process.env.WB_SLOW) { const i = src.indexOf('  function evalModel('), j = src.indexOf('  const chi=m=>'); if (i < 0 || j < i) throw new Error('inner loop not found'); src = src.slice(0, i) + FAST + src.slice(j); }
  global.window = global; (0, eval)(src);
}
function one([masses, sample, R, mu, kLo, kHi, step, dplx, out, alphas]) {
  loadModel(masses); const F = window.__wbFns, d = +dplx;
  let rows = rd('data/wb-dr4/rows.tsv').trim().split('\n').map(l => l.split('\t'));
  if (process.env.WB_ORDER) { let s = +process.env.WB_ORDER; const u = () => (s = (s * 48271) % 2147483647) / 2147483647; for (let i = rows.length - 1; i > 0; i--) { const j = Math.floor(u() * (i + 1)); [rows[i], rows[j]] = [rows[j], rows[i]]; } }   // the same pairs in another order
  if (d) rows = rows.map(r => { r = r.slice(); r[4] = String(+r[4] + d); r[5] = String(+r[5] + d); return r; });
  const [eC, aC] = sample === '25' ? [0.25, null] : [null, 0.050];
  const kept = rows.filter(r => { const P = F.pairs(r.join('\t'), eC, aC); return P.length && P[0].s >= 200 && P[0].s < 30000; }), clean = kept.filter(r => r[31] !== '1');
  window.__wbT = clean.map(r => r.join('\t')).join('\n');
  const KAP = []; for (let i = 0; i <= Math.round((kHi - kLo) / step); i++) KAP.push(+(+kLo + i * step).toFixed(4));
  const bR = F.beta(F.NU.rar), t0 = Date.now(), tag = 'x';
  window.__wbRun(tag, eC, aC, { manual: true, R: +R, grav: [['mu' + mu, y => 1 + mu * (bR(y) - 1)]], ALPHA: alphas ? alphas.split(',').map(Number) : [1.0, 1.3, 1.6, 2.0], FC: [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4], VK: [0.15, 0.3, 0.6, 1.2], KAP });
  while (window.__wbm[tag].step(1e9)[0] !== 'done');
  const s = window.__wbm[tag].summary, P = F.pairs(window.__wbT, eC, aC), far = P.filter(p => p.s >= 10000).map(p => bR(p.y) - 1);
  fs.writeFileSync(out, JSON.stringify({ masses, sample, R: +R, mu: +mu, dplx: d, KAP, kept: kept.length, N: s.N, secs: (Date.now() - t0) / 1000, boost_beyond_10000AU: far.reduce((a, b) => a + b, 0) / far.length,
    data: s.data, best: s.best['mu' + mu], all: window.__wbm[tag].all.map(q => [...q.slice(0, 4), +q[4].toFixed(4)]) }));
  console.log(out, s.N, s.best['mu' + mu].chi2, 'kappa', s.best['mu' + mu].kap, ((Date.now() - t0) / 1000).toFixed(0) + ' s');
}
function all([plan, workers]) {
  const jobs = JSON.parse(fs.readFileSync(plan)).filter(j => !fs.existsSync(j[8])); let n = 0, bad = 0; console.log(jobs.length, 'jobs');
  const next = () => { const j = jobs.shift(); if (!j) { if (!--n) console.log('finished,', bad, 'failed'); return; }
    const p = spawn('nice', ['-n', '10', process.execPath, '--max-old-space-size=3000', __filename, 'one', ...j.map(String)], { stdio: 'inherit' }); p.on('exit', c => { bad += c ? 1 : 0; next(); }); };
  for (let i = 0; i < +workers; i++) { n++; next(); }
}
const [mode, ...rest] = process.argv.slice(2); ({ one, all, table: () => console.log(published().map(q => q[0] + ' ' + q[1].toFixed(4)).join('\n')) })[mode](rest);
