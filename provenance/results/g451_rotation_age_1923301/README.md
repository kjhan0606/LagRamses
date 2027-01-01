# G451 gas expansion at similar elapsed times

The two models reach redshift 39 at different times after initialization.
For the closest comparison we paired the ΛCDM output at redshift 39 with
the QUMOND output at redshift 58.83. The difference in elapsed proper time
since redshift 99 is 0.327 Myr, or 0.64 per cent of the ΛCDM interval.
[Grammar job 1923301](accounting.psv) measured the ratios at the saved epochs.
We also checked QUMOND at the next output and at the same redshift as ΛCDM.
No centre, velocity or time series was interpolated.

| Model | Redshift | Time since initialization (Myr) | D | H D (km/s/kpc) | Mean radial speed divided by HR |
|---|---:|---:|---:|---:|---:|
| ΛCDM | 39 | 50.91 | 0.94508 | 9.039 | 0.6451 to 0.8522 |
| QUMOND | 58.83 | 50.59 | 1.00229 | 6.938 | 1.00246 to 1.00260 |
| QUMOND | 48.98 | 79.75 | 1.00440 | 5.309 | 1.00618 to 1.00629 |
| QUMOND | 39 | 128.69 | 1.00912 | 3.819 | 1.00907 to 1.01060 |

We measure the instantaneous fractional growth rate of the rms proper radius
of the gas in the 2,015 original comoving cells. D divides the growth rate
by the expansion rate H of the corresponding background. Gas can cross
the boundary. At comparable elapsed times the physical growth rate H D
is larger in ΛCDM, while D is smaller. In both models the gas expands.
The ordering in D also persists at each of the three aperture sizes in
[comparison.json](comparison.json).

The final column gives the range at 1, 2, 4 and 8 proper kpc around the
peak of the tagged gas in each run. We include Hubble expansion in the
proper radial velocity. The ring measurements and the fixed volume agree
on the sign of the departure from the Hubble flow. Each model selects a
different peak and rotation axis. No stellar system defines a rotation
curve at any of the sampled times.

Matching elapsed times leaves differences in scale factor and initial gas
perturbations. Both zooms use LLF after redshift 48.98. The closest QUMOND
output precedes the change from HLLC. The comparison cannot isolate the
force law or establish convergence of the small QUMOND excess.

## Reproduction

Run `sha256sum --strict -c bundle.sha256` and
`python3 -IsB verify.py | cmp - verified.txt` from this directory.
The verification compares the saved expansion ratios with the original
[redshift 58.83](../g451_pair_update_1899844/), [48.98](../g451_pair_update_1890162/)
and [39](../g451_pair_update_1923299/) measurements. The original file
`parents.sha256` lists paths on Grammar. The [motion check](../g451_motion_z39/)
uses the same elapsed times for a separate centrifugal balance calculation.
