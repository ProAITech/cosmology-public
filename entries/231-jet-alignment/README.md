# Entry 231: are radio galaxies aligned across the sky?

Workbench section 231 (id `jetalign`). The rule was frozen on 8 December 2026 (commit 3071dca, Workbench v308), before any position angle was read.

**Question.** Radio-galaxy axes have been reported aligned over 0.5–4° in a GMRT deep field, in FIRST and in LoTSS DR1. Is that alignment on the sky, or made by each telescope? A real alignment is the same for two telescopes; an instrumental one is not.

**Test.** The parallel-transported position-angle correlation ξ₊ between LoTSS DR2 and *different* FIRST sources 0.75–4° apart, built from HEALPix pixel sums (nside 128). The null is FIRST angles shuffled within 54 deg² cells, 1,000 times.

**Result.** Not aligned on the sky:
- **Across the telescopes:** LoTSS × FIRST gives t = −0.26, with ξ₊ below 1.7 × 10⁻⁴ at 95%.
- **Within each telescope:** each survey aligns with itself, LoTSS at t = +5.90 and FIRST at t = +3.34.
- **Against a sky alignment:** a common alignment would give a cross value of about 4.6 × 10⁻⁴, which is excluded at 4.6σ. At most 38% of the within-survey alignment can be on the sky.

After the result:
- **Own preferred angles:** LoTSS prefers about 63° at every declination. FIRST's preference turns toward north–south above +45°.
- **Flux:** the same-survey alignment is strongest in the fainter halves.

## Files

| file | what |
|---|---|
| `jet_alignment.py` | the frozen code: `sample` (positions, sizes, axis ratios), `synthetic`, `run` |
| `sample.json`, `synthetic.json` | selection, pair counts, file checksums; power on synthetic skies (before the run) |
| `results.json` | the frozen run |
| `posthoc.py`, `posthoc.json` | after the result: global angle preferences by declination; brighter and fainter halves |
| `figure.py`, `figure.svg` | Workbench Fig. 261 |

Run from the repository root with `.venv/bin/python -I`, in this order:
1. `jet_alignment.py sample`
2. `jet_alignment.py synthetic`
3. `jet_alignment.py run`
4. `posthoc.py`
5. `figure.py`

## Data (git-ignored)

- `data/lotss-dr2/LoTSS_DR2_v110_masked.srl.fits`: LoTSS DR2 source catalogue v1.1, masked (Shimwell et al. 2022, A&A 659, A1), from https://lofar-surveys.org/public/DR2/catalogues/LoTSS_DR2_v110_masked.srl.fits. 949,599,360 bytes, sha256 f5a9e7e93a35892fe5ab3b3fcfdd6574e1730a35e6ffeaa7dc5691bf7f752eae. Fetched 8 December 2026.
- `data/first-14dec17/first14.tsv`: FIRST catalogue, 14Dec17 version (Helfand, White & Becker 2015, ApJ 801, 26), VizieR VIII/92/first14 through the CfA mirror. Fetched with `https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=VIII/92/first14&-out=RAJ2000,DEJ2000,p(S),Fpeak,Fint,Rms,Maj,Min,PA,fMaj,fMin,fPA&-out.max=unlimited`. 93,699,562 bytes, sha256 55a584d97b7a8e07c7ceacb338fbaa7777e733bf2b150c47dc14bb37b18b3e99. Fetched 8 December 2026. The coordinates are sexagesimal.
