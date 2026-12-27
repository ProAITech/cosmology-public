# A cosmology inquiry: analysis code and derived results

This repository holds the analysis scripts, the derived results and the small data tables of an inquiry that tests claims made for plasma cosmology, and related open questions, against public data. A run of tests on public catalogues (Entries 164 onward) is the basis of nine papers, readable on [the website](https://proaitech.github.io/cosmology-public/) or in [`papers/`](papers/README.md). It is a copy of the working repository's code and results, which stays private; first made on 22 November 2026 and last brought up to date on 26 December 2026. The working repository's history is not included.

## Layout

| Path | What it holds |
|---|---|
| `entries/NNN-<slug>/` | One folder per larger test (from Entry 164 on): its scripts, its results files (`.json`), figures, and a README naming its data, what was fixed in advance, and what it found. |
| `code/` | Scripts and small data tables of the earlier entries (1–163) and of the smaller later ones (for example Entry 170, `code/neutron_li*.py`). `code/INDEX.md` lists them by entry. |
| `DATA.md` | Every raw catalogue and map the tests read: source, size and checksum, so the inputs can be fetched again. |
| `papers/` | Papers on these tests, readable here. |
| `site/` | The website: its builder, its look and [`control.json`](site/control.json), which turns the site and each paper on or off. |
| `requirements.txt` | The Python packages used. |

## Entries 164–251

| Entry | Question | Outcome | Code | Manuscript |
|---|---|---|---|---|
| 164 | Does the RM scatter of NVSS quasars grow with redshift? | flat | `entries/164-faraday-redshift/` |  |
| 165 | Do 43 voids at z = 0.03–0.06 that nobody had looked at warm the CMB (the test frozen in Entry 148)? | no hot-void effect | `entries/165-smica-voids/` |  |
| 166 | Do the RM steps across Orion A and Perseus follow the clouds? | not decided | `entries/166-spice-clouds/` |  |
| 167 | Is there an Mg II excess at the Giant Arc in DESI DR1? | no excess | `entries/167-desi-arc/` | Gigaparsec structures (Giant Arc) |
| 168 | Are gravitational waves stretched, with the LVK injection selection? | stretch confirmed | `entries/168-gw-injections/` |  |
| 169 | Is the Big Ring in DESI DR1 absorbers? | not tested | `entries/169-desi-ring/` |  |
| 170 | Can nucleons from evaporating black holes cut lithium (Eur. Phys. J. C 85, 1362; arXiv:2606.03316)? | no (theory check) | `code/neutron_li.py` | Lithium comment |
| 171 | Does the RM scatter of SPICE-RACS quasars grow with redshift? | growth claimed | `entries/171-spice-faraday-redshift/` | Faraday rotation and redshift |
| 172 | Does a current thread other galaxies (SPICE-RACS)? | unresolved | `entries/172-spice-galaxy-currents/` |  |
| 173 | Do Mg II absorber sight lines carry the growth (DESI DR1)? | unresolved | `entries/173-spice-desi-absorbers/` | Faraday rotation and redshift |
| 174 | Does the growth appear on sight lines not used before (Quaia)? | unresolved, narrowly | `entries/174-quaia-replication/` | Faraday rotation and redshift |
| 175 | Do quasar polarizations align once Planck’s dust is removed? | Galactic | `entries/175-quasar-polarization-dust/` | Quasar polarization alignments |
| 176 | How far from clusters does Faraday rotation show their plasma? | inside R500 only | `entries/176-cluster-faraday-profile/` | Cluster magnetic fields |
| 177 | Does the RM difference within double sources grow with redshift? | unresolved, narrowly | `entries/177-pair-differences-redshift/` | Faraday rotation and redshift |
| 178 | Has the cluster field changed since z ≈ 0.46? | unresolved | `entries/178-cluster-field-evolution/` | Cluster magnetic fields |
| 179 | Does the cluster signal repeat on the other half of the sky? | replicated | `entries/179-cluster-faraday-other-half/` | Cluster magnetic fields |
| 180 | Is the cluster rotation in front of the sources? | seen | `entries/180-cluster-faraday-background/` | Cluster magnetic fields |
| 181 | Can intervening haloes make the Faraday growth? | no (budget) | `entries/181-halo-faraday-budget/` | Faraday rotation and redshift |
| 182 | Does region A1 repeat on quasars measured after 2005? | not repeated | `entries/182-a1-new-quasars/` | Quasar polarization alignments |
| 183 | Can source luminosity be separated from redshift in the growth? | not with this sample (power study) | `entries/183-faraday-luminosity/` | Faraday rotation and redshift |
| 184 | Is Entry 113’s helium neutron clock right? | confirmed (check) | `code/neutron_clock_prymordial.py` |  |
| 186 | Is the cluster Faraday signal seen at 1.4 GHz (NVSS)? | no decision | `entries/186-nvss-clusters/` |  |
| 187 | Is the CMB colder around spirals at z = 0.02–0.05? | excluded | `entries/187-cmb-spirals/` | CMB around spirals |
| 188 | Does the rotation 144 MHz misses (SPICE-RACS minus LoTSS DR2 RM) grow with redshift? | not here | `entries/188-two-band-faraday/` |  |
| 189 | What is the Milky Way’s escape speed at the Sun in Gaia DR4 (method fixed before DR4)? | unresolved on DR4; the DR3 rerun undecided | `code/vesc_dr4.js` |  |
| 190 | Is there magnetized gas on the minor axis of ordinary galaxies at 0.9 GHz (Heesen et al. 2023, repeated)? | not seen | `entries/190-cgm-faraday/` |  |
| 191 | Do the Milky Way’s high-velocity clouds carry magnetic fields? | not seen | `entries/191-hvc-faraday/` |  |
| 192 | Is the Magellanic Bridge’s coherent field seen at 0.9 GHz? | unresolved | `entries/192-bridge-faraday/` |  |
| 193 | Do bright radio sources disturb the rotation measures near them, and does the cluster signal rest on them? | not seen; cluster signal stays | `entries/193-bright-sources/` |  |
| 194 | Do the quasars beside Arp's showcase galaxies (NGC 3628, NGC 3516, Arp 220), which Gaia DR3 could not decide, drift away from them in Gaia DR4? | seen at M82 by the rule, carried by a catalogued quasar that Gaia classifies as a star | `code/arp_dr4.js` |  |
| 195 | Do cosmic filaments carry currents? | not seen | `entries/195-filament-currents-dr2/` |  |
| 196 | Does the growth of Faraday rotation with redshift sit in sources depolarized across the band (patchy screens) or not (smooth screens)? | unresolved | `entries/196-depolarization-growth/` | Faraday rotation and redshift |
| 197 | Does one current thread the Galactic centre through the Fermi bubbles (a Bennett pinch of about 2.6e17 A)? | unresolved | `entries/197-bubble-current/` |  |
| 198 | Do disturbed galaxy clusters (large X-ray-to-BCG offset) hold more Faraday rotation than relaxed ones at the same mass? | no difference detected | `entries/198-cluster-state/` |  |
| 199 | Why do bright polarized sources show more Faraday rotation: jet cores (flat spectrum, compact) or lobes in group gas (steep, extended)? | excess in compact sources | `entries/199-bright-source-rotation/` |  |
| 200 | Does the Faraday growth with redshift sit in flat-spectrum (core-dominated) quasars? | flat-spectrum sources carry less than three quarters of the growth | `entries/200-cores-growth/` | Faraday rotation and redshift |
| 201 | If the 0.9 GHz Faraday growth is cosmic-web plasma, what field does it take, and is it allowed? | filaments 39–53 nG at z = 0 | `code/faraday_growth_fields.py` |  |
| 202 | Is the Faraday growth on the sky? | on the sky, not a SPICE-RACS artefact | `entries/202-growth-on-sky/` | Faraday rotation and redshift |
| 204 | Have cluster magnetic fields changed since redshift 1? | unresolved | `entries/204-cluster-field-evolution/` |  |
| 205 | Is the rotation feature at the Fermi bubbles’ base (Entry 197, post hoc) in nearby ionized gas? | not tested | `entries/205-axial-feature-halpha/` |  |
| 206 | Is the Faraday growth with redshift Galactic? | not concentrated where Galactic ionized gas is bright | `entries/206-growth-galactic/` | Faraday rotation and redshift |
| 207 | Can DESI DR1 weigh cluster wells by gravitational redshift (dark matter, depth 1, against plasma and stars alone, 0.157)? | not with DR1 | `entries/207-desi-grz/` |  |
| 208 | Does the Magellanic Bridge’s rotation follow its gas? | unresolved | `entries/208-bridge-hi/` |  |
| 209 | A current through the Fermi bubbles, with the rotation of nearby ionized gas (traced by Hα) removed: Entry 197 rerun. | unresolved | `entries/209-bubble-current-clean/` |  |
| 210 | A current through the Fermi bubbles, measured beyond the pulsars: extragalactic minus pulsar rotation against Entry 197’s template. | unresolved | `entries/210-bubble-pulsars/` |  |
| 211 | Does SDSS-V DR20 add enough SPICE-RACS sight lines to replicate the Faraday growth? | not with DR20 | `entries/211-sdss-dr20-growth/` |  |
| 212 | A current along the Abell 3667–3651 filament? | unresolved | `entries/212-filament-current-a3667/` |  |
| 213 | Do the 36 wide binaries that read γ = 1.6 hide companions? | some contamination; unresolved for the boost | `entries/213-wb36-dr4/` |  |
| 214 | Is the excess count dipole a faster Sun or a fixed added dipole? | added dipole preferred by the rule; unresolved with realistic errors | `entries/214-quaia-dipole-slices/` |  |
| 215 | Do the bridges between pairs of galaxy clusters carry Faraday rotation? | not seen | `entries/215-bridge-faraday/` |  |
| 217 | Is the Faraday-rotation reversal across Perseus a sharp step on the spine, and is it confined to the cloud's column? | not seen | `entries/217-perseus-vla/` |  |
| 218 | Do the published line-of-sight field reversals across Orion A, California and Perseus (Tahani et al. 2018) follow the Galaxy's own RM gradient, measured from SPICE-RACS off each cloud? | half of each reversal is the Galactic gradient | `entries/218-mcblos-gradient/` |  |
| 219 | Are cluster fields (Entry 176) as strong as the gas motions XRISM measures? | at Coma's centre dynamo-like | `code/cluster_field_motions.py` |  |
| 220 | Does Gaia DR4 measure the escape speed once its parallaxes are corrected with DPAC's recipe (tentative_parallax_bias) and its radial velocities cleaned? | unresolved | `entries/220-vesc-dr4-recipe/` |  |
| 221 | Do nearby galaxies drive currents out along their poles beyond 30 kpc (Entry 64's four-quadrant pattern), on SPICE-RACS DR2 around 117 UNGC galaxies? | unresolved by the rule | `entries/221-pole-currents/` |  |
| 222 | Where does the Milky Way's halo current flow? | none of the three readings fits | `entries/222-halo-rings-pulsars/` |  |
| 223 | Does the Faraday growth with redshift (Entries 171–174) appear in MIGHTEE-POL's faint polarized sources (MeerKAT, COSMOS and XMM-LSS, 255 with redshifts)? | unresolved by the rule, narrowly | `entries/223-mightee-growth/` | Faraday rotation and redshift |
| 224 | Does the cluster Faraday signal of Entries 176–180 appear on POSSUM pilot sight lines that SPICE-RACS never measured (16,674 sources; 329 inside R500 of 175 clusters)? | replicated | `entries/224-possum-clusters/` | Cluster magnetic fields |
| 225 | Do nearby galaxy groups carry magnetized gas out to 7 splashback radii (Anderson et al. 2024's intragroup and warm-hot excesses), tested on SPICE-RACS DR2 around 1,046 Tully (2015) groups with a turned-group null? | within 2 splashback radii not seen at the claimed size | `entries/225-group-whim/` | Cluster magnetic fields |
| 226 | Is the local universe flowing faster than the standard model allows? | unresolved against the standard model | `entries/226-desi-bulk-flow/` |  |
| 227 | Can the foreground cosmic web (DESI photometric LRGs, z = 0.4–1.0) tell whether the Faraday growth is intergalactic? | not with SPICE-RACS | `entries/227-growth-cosmic-web/` |  |
| 228 | Does the bulk flow hold when DESI DR1 and 6dFGSv are fitted together on two-thirds of the sky, against the standard model? | beyond the standard model by the frozen rule, withdrawn after the result: the DESI–6dF tie steps across the overlap | `entries/228-desi-6df-bulk-flow/` |  |
| 230 | Do galaxy clusters carry currents (Peratt's 1e17–1e19 A) or fields ordered across the whole cluster? | no order on cluster scales | `entries/230-cluster-currents/` |  |
| 231 | Are radio galaxies aligned across the sky (claimed at 0.5–4 deg in GMRT, FIRST and LoTSS DR1), or is the alignment made by the telescopes? | not aligned on the sky | `entries/231-jet-alignment/` |  |
| 232 | Does the Magellanic Bridge's rotation follow its gas clump by clump? | does not follow the Bridge's gas clump by clump | `entries/232-bridge-possum/` |  |
| 233 | Do star-forming clouds carry currents along their spines as a rule? | not seen | `entries/233-cloud-currents-stack/` |  |
| 234 | Does the Faraday growth with redshift (Entries 171–174; G = 62.8 ± 20.6 rad² m⁻⁴ per unit log10(1+z)) appear on POSSUM's survey sight lines that SPICE-RACS DR2 never measured (540 EMU-field pipeline polarisation catalogues in CASDA, project AS203, 943 MHz)? | replicated (t = +5.33) | `entries/234-possum-survey-growth/` | Faraday rotation and redshift |
| 235 | Does Gaia DR4 give the Milky Way's escape speed once every correction found after Entries 189 and 220 is fixed before the fit? | undecided: 582 (−62, +57) km/s, both halo and MOND within 2σ | `entries/235-vesc-dr4-checked/` |  |
| 236 | Do spiral galaxies spin one way more often toward RA 63°, Dec −39° (Shamir 2022), when classified by a classifier that cannot prefer a hand? | the claimed dipole is excluded at 3.1σ by the rule, 2.4–2.9σ on a realistic dilution; neighbours do not share their hand | `entries/236-spin-handedness/` |  |
| 237 | Do the walls of cosmic voids hold magnetized plasma strong enough to matter (Alfvén's cells)? | not seen | `entries/237-void-walls/` |  |
| 238 | Can the projected density of the nearby cosmic web test Entry 237's void-interior lean? | not with projected density | `entries/238-web-density/` |  |
| 239 | Can one primordial field of 5–10 pG ease the Hubble tension, make the cluster fields without a dynamo, fill the voids and make the Faraday growth? | no | `code/pmf_three_ways.py` |  |
| 240 | Are the large quasar groups of SDSS DR7 (Clowes et al.; the Huge-LQG) real structures? Independent DESI DR1 quasars counted in each group's volume. | as the standard model expects: +4% where SDSS shows +180%; the Huge-LQG shows nothing | `entries/240-quasar-groups/` | Gigaparsec structures (Giant Arc) |
| 241 | Do DESI DR1's Mg II absorbers corroborate the Huge-LQG? | not seen at the contrast of its main and branch sets; the conservative contrast is not excluded | `entries/241-lqg-absorbers/` | Gigaparsec structures (Giant Arc) |
| 242 | Is the Hercules–Corona Borealis Great Wall (gamma-ray bursts crowding at z = 1.6–2.1) a matter overdensity? | excluded as a matter overdensity | `entries/242-hcb-quasars/` | Gigaparsec structures (Giant Arc) |
| 243 | Does Gaia DR4 move the Milky Way Cepheid anchor of the Hubble constant (Riess et al. 2021)? | the tension stays: H0 = 72.1 from this anchor, 1.4% below EDR3 | `entries/243-cepheid-dr4/` |  |
| 244 | Does the Faraday growth with redshift appear behind radio galaxies, on SPICE-RACS sight lines the quasar sample never used? | replicated by the rule at exactly t = 2.00, but fragile: carried by one bin of photometric redshifts | `entries/244-photoz-growth/` | Faraday rotation and redshift |
| 246 | Does Gaia DR4 move the open-cluster Cepheid anchor of the Hubble constant (Riess et al. 2022)? | the tension stays: H0 = 72.5 from this anchor, 0.6% below EDR3 | `entries/246-cluster-cepheids-dr4/` |  |
| 247 | Does MOND predict the flattened lensing haloes Euclid DR1 measures around early-type galaxies? | not decisive | `code/mond_halo_flattening.py` |  |
| 248 | Is the cluster Faraday rotation of Entries 176–180 seen on radio galaxies that lie behind the cluster? | unresolved by the rule on radio galaxies alone (t = +2.10); with Entry 180's quasars t = +5.03 | `entries/248-cluster-hosts-behind/` | Cluster magnetic fields |
| 249 | Do POSSUM pilot sources that lie behind their cluster show the cluster Faraday excess? | unresolved by the rule (t = +2.90) | `entries/249-possum-hosts-behind/` | Cluster magnetic fields |
| 250 | Do galaxy clusters depolarize background radio sources at 144 MHz, and how far out? | depolarized inside R500; unresolved at 1–2 R500 | `entries/250-lofar-depolarization/` | Cluster magnetic fields |
| 251 | Do clusters depolarize, at 144 MHz, the LoTSS sources that have no redshift (a replication of Entry 250)? | replicated inside R500; unresolved at 1–2 R500 | `entries/251-lofar-noz/` | Cluster magnetic fields |

Entry 170 also uses `code/neutron_li_primat.py`, `code/neutron_li_shapes.py`, `code/neutron_li_prymordial.py` and `code/neutron_li_protons.py`. Entry 184 is `code/neutron_clock_prymordial.py`. Entries 185, 203, 216, 229 and 245 are summary tables and have no code. Smaller checks from December 2026 are in `code/`: `cluster_field_motions_2026.py` (a follow-up of Entry 219), `tau_2026_check.py` (Entry 95), `void_halo_mkn501.py` (Entry 239) and `mond_halo_flattening_*` (Entry 247). Entry 189 is `code/vesc_dr4.js` with its rehearsal on Gaia DR3 and synthetic data, `code/vesc_dr4_rehearsal.json`; its run on DR4 is `code/vesc_dr4_result.json` (Entry 151’s DR3 query is `code/gaia_vesc.js`).

## Running

- Python 3.12 with the packages in `requirements.txt` (numpy, scipy, healpy, astropy, h5py). The scripts in `code/` need only numpy and scipy.
- Fetch the raw data listed in `DATA.md` into `data/`.
- Scripts in `entries/` run from the repository root, for example `python3 entries/176-cluster-faraday-profile/cluster_rm.py`. Many keep intermediate files in `entries/*/work/`, which git ignores; each README gives the order in which its scripts run. Scripts in `code/` run from inside `code/`.
- One-command reproductions: `entries/176-cluster-faraday-profile/reproduce.py` (Entries 176–180 and 193), `entries/174-quaia-replication/reproduce.py` (171, 173, 174, 177, 181, 188), `entries/167-desi-arc/reproduce.py`, `entries/175-quasar-polarization-dust/reproduce.py`, `entries/187-cmb-spirals/reproduce.py` and `code/neutron_li_reproduce.py` (170) check the raw files' sizes and checksums, rerun the analyses, compare every number with the committed results file and put the committed files back (engine `code/reproduce_kit.py`; `--quick` checks the data only). On 8 December 2026 all came back identical, apart from the lithium network files, which agree to the solver's tolerance.
- A script prints the numbers its entry quotes and writes its results file beside itself. Running it again overwrites that file with the same numbers.
- The `.js` files were run in a browser tab against live catalogue services and are kept as a record of the query.
- A few earlier scripts read the inquiry's pages (`forecasts2.py` and `scoreboard92.py` read the Gap Map), which are not part of this repository.

## Pre-registration

Most tests from Entry 164 on were decided by a rule (the statistic, the null test and the thresholds) fixed before the data were combined, in a dated commit to the private working repository. Each entry's README states what was fixed and what had already been read. The dated records are not part of this repository; they are available from the corresponding author on request.

## Licence

The code is under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE), copyright 2026 Pro AI Technology, LLC. It gives everyone the MIT License's permissions except Anthropic, PBC, its affiliates and the systems run for their benefit. Copies and derived works must keep the notice and the exclusion. That makes the code source-available, not open source. It covers the scripts, the results files and the READMEs in `code/` and `entries/`, and the website's code in `site/`.

The papers in `papers/` and the figures in `papers/`, `code/` and `entries/` are under [Creative Commons Attribution-NonCommercial-NoDerivatives 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) (CC BY-NC-ND 4.0, [full text](papers/LICENSE)), copyright 2026 Pro AI Technology, LLC. Anyone may copy and share them with credit, unchanged and not for commercial use. For anything else, please ask in an [issue](https://github.com/ProAITech/cosmology-public/issues).

Neither licence covers:

- **The website's own text and pictures**, outside the papers. Please read, link and quote them; other rights are reserved.
- **Data from other people.** The small tables taken from published catalogues, and the raw files listed in `DATA.md`, keep the terms of their sources. The website's sky data is a sample of SPICE-RACS DR2 (CSIRO, CC BY 4.0).
- **`code/neutron_li_prymordial.py`**, which edits and runs the source of PRyMordial (GNU GPL, version 3 or later).
- **The fonts** in `site/fonts/`, under the SIL Open Font License (texts beside them).

Some scripts call healpy (GNU GPL) or PRyMordial. Neither package is included here, and each keeps its own licence.

## Contact

Tony Tong, Pro AI Technology. Write through the issues of this repository.
