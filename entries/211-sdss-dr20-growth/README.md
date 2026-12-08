# Entry 211: does SDSS-V DR20 add enough sight lines to replicate the Faraday growth? A power note

No rule is frozen and no rotation measure is read. SDSS-V DR20 (July 2026) quasars are matched to SPICE-RACS DR2 sources by
position, leaving out every source that already carries a Milliquas v8, DESI DR1 or Quaia redshift (Entries 171, 173, 174),
with Entry 174's latitude and neighbour cuts.

Result (7 December 2026, `count.json`): of 295,305 DR20 quasars south of Dec +50, 2,410 fall within 10" of a SPICE-RACS
source, and 402 of those are new usable sight lines (median z 0.93; 336 from SPIDERS, the eROSITA follow-up). At the union's
rate that gives t of about 0.7, so a frozen replication on them would not decide. With POSSUM's public pilot (508 new
sight lines, `code/possum_growth_power.py`) about 900, t of about 1. DR20 redshifts agree with Milliquas within 0.01 in
(1+z) for 96% of the 1,042 sources both have.

Data: `data/sdss-dr20-qso/dr20_qso_dec_lt50.csv` (SDSS DR20 SkyServer, https://skyserver.sdss.org/dr20, table spAll,
query run 7 December 2026 in eight RA chunks and joined:
`SELECT sdss_id, catalogid, racat, deccat, fiber_ra, fiber_dec, z, z_err, mjd, firstcarton, programname, survey FROM spAll
WHERE specprimary=1 AND class='QSO' AND zwarning=0 AND fiber_dec<50`; 46,273,595 bytes, 296,180 rows with the header,
sha256 da7928869cb846ede1bbdf6e2f9f8a8e1a7f77ee1bbc02e8bc8a15727fa9b83f). SPICE-RACS DR2, Milliquas v8, DESI DR1 and Quaia as
`entries/174-quaia-replication/quaia_growth.py`.

Run from the repository root: `.venv/bin/python -I entries/211-sdss-dr20-growth/count.py`
