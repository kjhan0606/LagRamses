# NGC 1672 outside the bar | sensitivity to molecular gas

Grammar 1775499 used phangs_geometry 192 256, 1775501 used hi_geometry
256 384, 1775522 used infrared_geometry 256 384 and 1775503 used
phangs_geometry 384. Job 1775523 recomputed each contrast from the
three accelerations and checked all 315 rows. Each subdirectory holds
one job's files. The input manifests refer to the original run directories.

The [fixed apertures](../mhongoose_ngc1672_outer_1766068/) are at 120,
152 and 184 arcsec. We average the inward force over eleven opposing
pairs about the S4G centre, then compare log acceleration at 152 arcsec
with interpolation in log radius between the endpoints. Positive gaps
mean a larger contrast in QUMOND. The same stellar map (M/L 0.5) and
gas map enter both models. Nine NFW choices vary the stellar mass
relation by 0 or ±0.15 dex and concentration by 0 or ±0.11 dex.

The measured case includes only CO pixels with a finite intensity
and a positive finite uncertainty, using 4.35/0.65 for CO(2–1).
At H I pixel centres outside this footprint we add 30 per cent of the
local atomic gas mass including helium. We apply this perturbation
in each of three 32 arcsec annuli separately, then jointly over
104–200 arcsec. This chosen fraction tests sensitivity. It supplies
no observational upper limit. The script checks the enclosed stellar
and signed H I masses against the original imaging analysis before
redistributing negative flux within annuli.

The periodic reference solver uses a 192 kpc cube and exponential
scale heights of 300 pc for stars and 200 pc for gas. It solves both
Poisson equations on a uniform grid with no external field. This is
a fixed-source calculation. It omits live halo response, streaming
and beam convolution. The three orientations describe sensitivity
to projection. No measured rotation velocities enter the comparison.

## Results in dex

| Orientation | Nominal gap at 384 | Paired range at 384 | Largest absolute gas shift | Largest absolute change from 256 to 384 |
|---|---:|---:|---:|---:|
| PHANGS | 0.00915 | 0.00366 to 0.01510 | 0.00169 | 0.00256 |
| H I | 0.00502 | 0.00283 to 0.00653 | 0.00092 | 0.00010 |
| Infrared | 0.00569 | 0.00173 to 0.01022 | 0.00152 | 0.00090 |

The nominal case uses the central halo relation and measured gas.
In summary.json the triples give QUMOND, baryons plus NFW and their
difference. All matched gaps at 384 are positive. Allowing different
gas scenarios for the two fits gives overlapping ranges for PHANGS
and infrared. Under PHANGS the ranges are 0.02397–0.02953 and
0.01183–0.02465 dex. The H I ranges are disjoint by only 0.00052 dex.
These are envelopes of discrete choices. They do not assign probabilities.
The PHANGS grid shift exceeds the gas shift. Convergence and a
discriminating measurement remain unestablished.

Job 1775502 stopped because individual relative forces did not all
point inward. Its dependent job 1775509 was cancelled. The replacement
1775522 records every exception in directional.txt. At 384, subtracting
the central acceleration makes 3–5 of 22 outer directions point outward
for Newtonian baryons (field 0). All raw radial values and all QUMOND
values (field 1) point inward. No direction was dropped. The signed
mean over opposing pairs agrees with the raw mean to relative tolerance
1e-10 and is positive. This check validates the mean only. Individual
outward samples cannot be interpreted as circular speeds.
