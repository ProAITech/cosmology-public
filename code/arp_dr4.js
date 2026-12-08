/* arp_dr4.js — Workbench Entry 194: Arp's ejected quasars on Gaia DR4. The motion test of Entry 17, rerun unchanged on DR4,
   and the showcase fields that DR3 could not decide. Runs in a browser tab on https://gea.esac.esa.int (same-origin TAP);
   everything stays in browser memory.

   1. loadInputs()   Entry 17's code (code/arp_proper_motion.js from the public repository at commit bf3de8a, sha256 checked)
                     and its catalogues from VizieR (CfA mirror): Milliquas v8 (VII/294), Tully's Nearby Galaxies (VII/145),
                     Karachentsev's Updated Nearby Galaxy Catalog (J/AJ/145/101). Exactly Entry 17's columns.
   2. matchDR3()     Entry 17's match: Milliquas positions uploaded in blocks of 25,000 to GAVO (dc.g-vo.org, gaia.dr3lite),
                     every DR3 source within 0.6", nearest kept, matches counted. Adds the DR3 source_id.
   3. mapDR4(tap)    For each matched row that can enter the stack or a field (type Q, redshift not from Gaia or Milliquas,
                     z >= 0.1): the nearest DR4 source listed for its DR3 source in gaiadr4.dr3_neighbourhood, and that
                     source's DR4 pmra, pmdec, errors, parallax, error, G and RUWE. sep and nm stay those of the DR3 match.
                     DR4 has no astrometric_params_solved; aps is set to 31 when pmra, pmdec and parallax are all present and
                     to 3 otherwise, which is exact on DR3 (section 194). Queries of `size` ids (2,000 by default).
   4. arp4()         Entry 17's code with one token changed: the parallax zero point in quasars(), +0.017 mas (DR3) becomes
                     +0.047 mas (DR4's quasar median, Workbench section 189). Nothing else differs.
   5. run4()         The stack, ARP.run() unchanged, on DR4; the showcase fields; the decisions frozen in Workbench section 194.
   Rehearsal: with D.g = the DR3 match, ARP.run() reproduces Entry 17's table row for row (section 194). */
window.ARPDR4=(function(){
  const PUB='https://raw.githubusercontent.com/ProAITech/cosmology-public/bf3de8a/code/arp_proper_motion.js';
  const SHA='33624bf4dd30663d808615575b0289cf76456feee2255f7a89e181a992bdc3fe';
  const VZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=';
  const sha=async s=>[...new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(s)))].map(b=>b.toString(16).padStart(2,'0')).join('');
  const DEG=Math.PI/180;
  // The showcase fields: centre, radius (arcmin), distance (Mpc) as in Entry 17. A larger distance would lower the predicted drift
  // in proportion.
  const FIELDS=[
    {name:'M82',ra:148.9685,de:69.6797,r:15,D:3.53},
    {name:'NGC 4258',ra:184.7396,de:47.3040,r:10,D:7.58},
    {name:'NGC 3628',ra:170.0709,de:13.5893,r:30,D:11.0},
    {name:'NGC 3516',ra:166.6979,de:72.5686,r:15,D:38.9},
    {name:'Arp 220',ra:233.7379,de:23.5032,r:45,D:78.0}];
  const VEJ=12000, KV=4.740, SHARE_V=7400;   // Arp and the Burbidges' mean ejection speed; Entry 17's slowest model, sideways mean
  const predMuas=D=>VEJ/(KV*D*1000)*1000;    // micro-arcsec/yr at D Mpc

  async function tsv(src,cols){ const t=await (await fetch(VZ+src+'&-out='+cols+'&-out.max=unlimited&-oc.form=dec')).text();
    const L=t.split('\n').filter(l=>l&&l[0]!=='#'); const H=L[0].split('\t').map(s=>s.trim()); return {H,rows:L.slice(3).map(l=>l.split('\t')).filter(r=>r.length>=H.length)}; }
  async function loadInputs(){
    const src=await (await fetch(PUB)).text(); const h=await sha(src); if(h!==SHA) throw new Error('arp_proper_motion.js sha256 '+h);
    window.__srcARP=src; (0,eval)(src); window.D=window.D||{};
    const obj=t=>t.rows.map(r=>Object.fromEntries(t.H.map((k,i)=>[k,r[i].trim()])));
    D.nbg=obj(await tsv('VII/145/catalog','Name,_RAJ2000,_DEJ2000,R,MB,D25,RVel,HubCode,GLAT'));
    D.ungc=obj(await tsv('J/AJ/145/101/catalog','Name,_RAJ2000,_DEJ2000,Dist,BMag,KLum,a26,TT'));
    const m=await tsv('VII/294/catalog','RAJ2000,DEJ2000,Type,z,rz'), ix=k=>m.H.indexOf(k);
    D.mq={ra:Float64Array.from(m.rows,r=>+r[ix('RAJ2000')]),de:Float64Array.from(m.rows,r=>+r[ix('DEJ2000')]),
      z:Float64Array.from(m.rows,r=>r[ix('z')].trim()===''?NaN:+r[ix('z')]),ty:m.rows.map(r=>r[ix('Type')].trim()),rz:m.rows.map(r=>r[ix('rz')].trim())};
    return {code:h, nbg:D.nbg.length, ungc:D.ungc.length, mq:D.mq.ra.length};
  }
  const blank=n=>({pmra:new Float64Array(n).fill(NaN),pmde:new Float64Array(n).fill(NaN),ea:new Float64Array(n).fill(NaN),ed:new Float64Array(n).fill(NaN),
    plx:new Float64Array(n).fill(NaN),eplx:new Float64Array(n).fill(NaN),G:new Float64Array(n).fill(NaN),ruwe:new Float64Array(n).fill(NaN),
    aps:new Int32Array(n),sep:new Float64Array(n).fill(Infinity),nm:new Int32Array(n)});
  const num=v=>v===''||v===undefined?NaN:+v;
  async function matchDR3(conc=3){
    const N=D.mq.ra.length,B=25000,G=Object.assign(blank(N),{sid:new Array(N).fill('')});
    const Q='SELECT t.id, g.source_id, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.ruwe, g.astrometric_params_solved, DISTANCE(t.ra,t.dec,g.ra,g.dec)*3600 AS sep FROM TAP_UPLOAD.t1 AS t JOIN gaia.dr3lite AS g ON DISTANCE(t.ra,t.dec,g.ra,g.dec)<0.6/3600';
    const block=async b=>{ const lo=b*B,hi=Math.min(N,lo+B); let td=''; for(let i=lo;i<hi;i++) td+=`<TR><TD>${i}</TD><TD>${D.mq.ra[i]}</TD><TD>${D.mq.de[i]}</TD></TR>`;
      const vot=`<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE><FIELD name="id" datatype="int"/><FIELD name="ra" datatype="double" unit="deg"/><FIELD name="dec" datatype="double" unit="deg"/><DATA><TABLEDATA>${td}</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>`;
      for(let a=0;a<4;a++){ try{ const fd=new FormData(); for(const [k,v] of [['REQUEST','doQuery'],['LANG','ADQL'],['FORMAT','csv'],['MAXREC','200000'],['UPLOAD','t1,param:tab'],['QUERY',Q]]) fd.append(k,v);
          fd.append('tab',new Blob([vot],{type:'application/x-votable+xml'}),'tab.xml');
          const r=await fetch('https://dc.g-vo.org/tap/sync',{method:'POST',body:fd}),t=await r.text(); if(!r.ok||!t.startsWith('id,')) throw new Error(r.status+' '+t.slice(0,120));
          const L=t.trim().split(/\r?\n/),H=L[0].split(','),x=k=>H.indexOf(k);
          for(const l of L.slice(1)){ const v=l.split(','),i=+v[x('id')],s=+v[x('sep')]; G.nm[i]++; if(s<G.sep[i]){ G.sep[i]=s; G.sid[i]=v[x('source_id')];
            G.pmra[i]=num(v[x('pmra')]);G.pmde[i]=num(v[x('pmdec')]);G.ea[i]=num(v[x('pmra_error')]);G.ed[i]=num(v[x('pmdec_error')]);
            G.plx[i]=num(v[x('parallax')]);G.eplx[i]=num(v[x('parallax_error')]);G.G[i]=num(v[x('phot_g_mean_mag')]);G.ruwe[i]=num(v[x('ruwe')]);G.aps[i]=+v[x('astrometric_params_solved')]; } }
          return; }catch(e){ if(a===3) throw e; await new Promise(z=>setTimeout(z,5000*(a+1))); } } };
    const q=[...Array(Math.ceil(N/B)).keys()]; await Promise.all(Array.from({length:conc},async()=>{ while(q.length) await block(q.shift()); }));
    D.g3=G; let matched=0; for(let i=0;i<N;i++) if(G.nm[i]>0) matched++; return {matched};
  }
  // Rows that can enter the stack (z >= 0.5) or a field (z >= 0.1): the type and redshift-source cuts of Entry 17's quasars().
  const eligible=i=>{ const m=D.mq; return m.ty[i].indexOf('Q')>=0&&m.z[i]>=0.1&&!({GAIA3:1,MQ:1,'':1})[m.rz[i]]&&D.g3.nm[i]>0; };
  async function mapDR4(tap,conc=5,size=2000){
    const N=D.mq.ra.length,G=blank(N),by={}; for(let i=0;i<N;i++) if(eligible(i)) (by[D.g3.sid[i]]=by[D.g3.sid[i]]||[]).push(i);
    for(let i=0;i<N;i++){ G.sep[i]=D.g3.sep[i]; G.nm[i]=D.g3.nm[i]; }
    const ids=Object.keys(by), chunks=[]; for(let k=0;k<ids.length;k+=size) chunks.push(ids.slice(k,k+size));
    const st={chunks:chunks.length,done:0,rows:0,matched:0}; window.__arp4map=st;
    const one=async c=>{ const res=await tap(`SELECT n.dr3_source_id, n.angular_distance, g.source_id, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.ruwe FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id WHERE n.dr3_source_id IN (${c.join(',')})`);
      const best={}; for(const o of res){ const d=+o.angular_distance; if(!best[o.dr3_source_id]||d<best[o.dr3_source_id].d) best[o.dr3_source_id]={d,o}; }
      for(const [s,{o}] of Object.entries(best)) for(const i of by[s]||[]){ G.pmra[i]=num(o.pmra);G.pmde[i]=num(o.pmdec);G.ea[i]=num(o.pmra_error);G.ed[i]=num(o.pmdec_error);
        G.plx[i]=num(o.parallax);G.eplx[i]=num(o.parallax_error);G.G[i]=num(o.phot_g_mean_mag);G.ruwe[i]=num(o.ruwe);G.aps[i]=(isFinite(G.pmra[i])&&isFinite(G.pmde[i])&&isFinite(G.plx[i]))?31:3; st.matched++; }
      st.rows+=res.length; st.done++; };
    const q=chunks.slice(); await Promise.all(Array.from({length:conc},async()=>{ while(q.length) await one(q.shift()); }));
    D.g4=G; return st;
  }
  // Entry 17's code with DR4's parallax zero point; returns a separate object so that window.ARP stays Entry 17's.
  function arp4(){ const a='Math.abs((g.plx[i]+0.017)/g.eplx[i])', b='Math.abs((g.plx[i]+0.047)/g.eplx[i])';
    if(window.__srcARP.split(a).length!==2) throw new Error('zero-point token not found once');
    const keep=window.ARP; (0,eval)(window.__srcARP.replace(a,b)); const A=window.ARP; window.ARP=keep; return A; }
  // Weighted mean outward (radial) and sideways drift of the quasars of Q within r arcmin of a field centre, micro-arcsec/yr.
  function field(A,Q,f){ const u=A.unit(f.ra,f.de),cm=Math.cos(f.r/60*DEG); let wr=0,sr=0,wt=0,st=0,n=0; const q=[];
    for(let j=0;j<Q.n;j++){ const dot=u[0]*Q.x[j]+u[1]*Q.y[j]+u[2]*Q.z[j]; if(dot<cm) continue;
      const s=Math.sqrt(Math.max(1e-24,1-dot*dot)),ox=-(u[0]-dot*Q.x[j])/s,oy=-(u[1]-dot*Q.y[j])/s,oz=-(u[2]-dot*Q.z[j])/s;
      const oE=-Q.sa[j]*ox+Q.ca[j]*oy, oN=-Q.sd[j]*Q.ca[j]*ox-Q.sd[j]*Q.sa[j]*oy+Q.cd[j]*oz;
      const mr=Q.pa[j]*oE+Q.pd[j]*oN, er=Math.hypot(Q.ea[j]*oE,Q.ed[j]*oN), mt=-Q.pa[j]*oN+Q.pd[j]*oE, et=Math.hypot(Q.ea[j]*oN,Q.ed[j]*oE);
      wr+=1/er**2; sr+=mr/er**2; wt+=1/et**2; st+=mt/et**2; n++; q.push({i:Q.idx[j],sepArcmin:+(Math.acos(Math.min(1,dot))/DEG*60).toFixed(2),z:D.mq.z[Q.idx[j]],mr:mr*1000,er:er*1000}); }
    const out={name:f.name,n,D:f.D,r:f.r,pred:predMuas(f.D),quasars:q.sort((a,b)=>a.sepArcmin-b.sepArcmin)};
    if(n){ out.mr=sr/wr*1000; out.er=1000/Math.sqrt(wr); out.mt=st/wt*1000; out.et=1000/Math.sqrt(wt); out.ul95=Math.max(out.mr,0)+1.645*out.er; out.vr=out.mr/1000*KV*f.D*1000; out.ver=out.er/1000*KV*f.D*1000; }
    out.decision=n<2?'not tested (fewer than two quasars)':((out.mr>3*out.er&&Math.abs(out.mt)<2*out.et)?'outward motion seen at this field':(out.ul95<out.pred?'excluded at this field':'not decided'));
    return out; }
  function decideStack(R){ const w=R.rows.find(x=>x.kpc[0]===0&&x.kpc[1]===200), r=w.r, t=w.t, v=w.v;
    const ul=Math.max(v.mean,0)+1.645*v.err, share=ul/SHARE_V;
    const d=(r.mean>3*r.err&&Math.abs(t.mean)<2*t.err)?'outward motion seen':(share<0.05?'ejection excluded as a general account':'unresolved');
    return {within200:w, ul95_kms:ul, share95:share, decision:d}; }
  // The DR4 run. g = D.g4 (DR4) or D.g3 (the DR3 rehearsal); zero point by the code: DR4 uses arp4(), DR3 Entry 17's ARP.
  function run4(g,dr4){ const A=dr4?arp4():window.ARP, keep=D.g; D.g=g;
    try{ const R=A.run(), Qf=A.quasars({zmin:0.1,clip:0}); return {stack:R, stackDecision:decideStack(R), fields:FIELDS.map(f=>field(A,Qf,f)), kfac:Qf.kfac}; }
    finally{ D.g=keep; } }
  return {FIELDS,VEJ,SHARE_V,predMuas,loadInputs,matchDR3,mapDR4,arp4,field,decideStack,run4};
})();
