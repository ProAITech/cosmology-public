// Entry 189 correction (7 December 2026): run the committed fitting code (code/vesc_dr4.js, unchanged) on the re-queried DR4 rows with
// rv_chisq_pvalue added from gaiadr4.all_source_rvs.  Usage: node code/vesc_dr4_rvvar_run.js data/gaia-dr4-vesc/rows_dr4_with_pval.json
const fs = require('fs'); const V = require('./vesc_dr4.js');
const rows = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const out = V.runAll(rows, s => process.stderr.write(s + '\n'));
for (const k in out.variants) if (out.variants[k]) delete out.variants[k].profile;
if (out.main) delete out.main.profile;
console.log(JSON.stringify(out));
