# G451 gas and particle counts before the first common L12 output

At 11:48 KST on 2 January 2027 both runs were advancing toward
a = 0.011699877790578905 (z = 84.471). They read the L12 subset of
the same L13 initial condition hierarchy. The [log sample](pair.json)
ends after 146 complete updates in ΛCDM and 152 in QUMOND. No stars
or sinks appeared in the particle counts. For ΛCDM the merged particle
lists reach a = 0.01139435, one update behind the final gas record.
QUMOND counts particles after its last completed star formation call.

| Quantity | ΛCDM 1914121 | QUMOND 1914122 |
| --- | ---: | ---: |
| Redshift of last gas record | 86.684 | 85.170 |
| Maximum fractional gas mass change | 1.22e-13 | 2.00e-14 |
| Maximum fractional tagged gas mass change | 3.90e-13 | 9.45e-14 |
| Mean seconds per update over the last ten | 222.08 | 180.92 |
| Updates to target at that rate | 29 | 9 |
| Estimated target time (KST) | 13:33 | 12:13 |

The [earlier comparison](../g451_l12_pair_1914122/) defines the reference
masses and timing of the inventories. The new sample covers 730 ΛCDM
cooling records and 1,976 QUMOND cooling pairs. Across 305 QUMOND field
records the largest solver residual was 9.65e-10. This measures algebraic
convergence. Force accuracy across refinement boundaries remains untested
by this statistic.

We [extrapolated](estimate.json) from the last 5, 10 and 20 complete
steps. For each window the script divides the remaining change in scale
factor by the mean change per step and rounds up. It adds the estimated
duration to the [job start](start.psv) and elapsed solver time. The
window choices give 13:32–13:37 for ΛCDM and about 12:13 for QUMOND.
These estimates omit startup overhead outside the solver, output and
verification. They do not forecast the appearance of a galaxy.

The [dependencies](next.txt) at 11:48:53 show that the resolution
comparison 1915730 also needs L13 jobs 1915476 and 1915477. Both were
waiting for priority. Planner 1919454 follows that comparison. The
earlier L12 sequence to redshift 29 runs separately.

Run `sha256sum --strict -c checksums.sha256` here and then
`OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -IsB estimate.py`
on Grammar. The [script](estimate.py) uses the archived log lengths and
digests to reconstruct the sample without reading any snapshots.
