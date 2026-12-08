# Entry 233: currents along star-forming clouds as a rule? A stack over six clouds

Workbench section 233 (id `cloudstack`). The rule was frozen on 8 December 2026 (commit 37efab4, Workbench v313), before any rotation measure was fitted across these spines.

**Question.** Earlier entries tested three clouds one at a time:
- NVSS steps of 24–35 rad/m² at the spines of Orion A and Perseus (Entries 161 and 162).
- Not decided on SPICE-RACS (Entry 166).
- No sharp step on Perseus's VLA grid (Entry 217).
- Mostly the Galaxy's gradient across Orion A and California (Entry 218).

Do clouds carry currents along their spines as a rule?

**Test.**
- **Spines** come from SFD dust alone (`positions.py`): a plane is fitted with clipping, and the spine is the principal axis of the excess. A cloud needs an axis ratio of at least 1.5; Taurus and Ophiuchus fail.
- **Fit:** Entry 166's step fit on SPICE-RACS DR2 at six clouds (Orion B, California, Lupus, Corona Australis, Chamaeleon I, Musca).
- **Null:** each frame moved across the sky (91–122 placements per cloud; California 36).
- **Stack:** a sign-free S with a bootstrap null, plus an orientation check.

**Result.** By the rule, not seen:
- **The stack:** S = 1.41 against 5.9 ± 4.4, so p_S = 0.93.
- **Bound:** the typical step is below 4.0 rad/m² at 95% (under 8 × 10¹⁴ A at 0.03 cm⁻³), so currents of Entry 161's size (24.8 rad/m², 5 × 10¹⁵ A) are excluded as a rule.

After the result:
- **The bound's luck:** S fell low. A median null sky would give a bound of 15.8 rad/m², and an 84th-percentile one 22.0. So the rule's half-size line is passed only by luck, while Entry 161's size is excluded robustly.
- **Error inflation:** the sky inflates the formal step errors 3.2–4.6 times.

## Files

| file | what |
|---|---|
| `positions.py`, `positions.json` | spines from dust, windows and null placements; positions only |
| `cloud_stack.py` | the frozen code: `synthetic`, `run` |
| `synthetic.json` | power on synthetic skies (before the run) |
| `results.json` | the frozen run |
| `posthoc.py`, `posthoc.json` | after the result: the bound for a median or unlucky null sky; eight clouds; error inflation |
| `figure.py`, `figure.svg` | Workbench Fig. 263 |

Run from the repository root with `.venv/bin/python -I`, in this order:
1. `positions.py`
2. `cloud_stack.py synthetic`
3. `cloud_stack.py run`
4. `posthoc.py`
5. `figure.py`

## Data

- SPICE-RACS DR2 (Thomson et al. 2026), through Entry 171's cache `entries/171-spice-faraday-redshift/work/spice_rm.npz`, merged per source with Entry 174's loader.
- `data/sfd-ebv/lambda_sfd_ebv.fits`: SFD E(B−V) (Schlegel, Finkbeiner & Davis 1998) on HEALPix, NASA LAMBDA, https://lambda.gsfc.nasa.gov/data/foregrounds/SFD/lambda_sfd_ebv.fits. 25,174,080 bytes; the checksum is in `entries/217-perseus-vla/README.md`.
