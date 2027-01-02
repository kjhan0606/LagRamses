# Comparing G451 to SPARC at the same baryonic acceleration

The two existing G451 outputs have zero active stars in both models.
The [first](status_1923728.json) and [second](status_1923742.json)
checks therefore return no projected rotation curves. Neither output
gives a measurement of the radial acceleration relation (RAR).

## How the reference sample changes

In the [archived SPARC data](../g451_rar_inputs_1923559/reference.json),
22 galaxies span the interval from −11.25 to −11.00 in log10 of the
baryonic acceleration in m s⁻² when the disc mass-to-light ratio
is 0.5. Requiring the same continuous part of each rotation curve
to cover that interval for both 0.5 and 0.7 leaves 15 galaxies.
At the midpoint, the median log10 of the observed acceleration
relative to the empirical RAR is +0.00244 dex for the original
selection and +0.03423 dex for the restricted selection. Both
numbers use 0.5. The change reflects how we select galaxies
and sections of their rotation curves.

To isolate the effect of the disc mass-to-light ratio, we use the
same galaxies and catalogue rows for 0.5 and 0.7. The bulge value
stays at 0.7. The earlier table gives a median change of −0.03649 dex
across individual galaxies at the same midpoint. The difference
between the two sample medians can have a different value. The
[verification script](../../tools/verify_g451_paired_sparc.py)
reports both the effect of selection at 0.5 and the difference
between the medians at fixed selection.

## Application to G451

The [comparison](../../tools/g451_paired_sparc.py) starts from a
[stellar analysis](../g451_watch_comparison_d02c237ca/). It requires
the two models to have projected rotation curves at a common
inclination. The radii can differ. All three reconstructions of the
baryonic field must support the same range of decreasing acceleration.
For each such range we compare the models at the two ends and at
the logarithmic midpoint. A SPARC galaxy contributes once if a
continuous part of its observed rotation curve covers all three
points. The code never extrapolates. If no galaxy qualifies it
reports only the contrast between the models.

To measure how the residual changes with radius, we subtract the
inner value from the outer value along each sightline before taking
the median. The same observed reference cancels in the difference
between QUMOND and ΛCDM. SPARC provides a local comparison sample.
It cannot establish how the RAR evolves with redshift.

## Reproducibility

[Job 1924796](admitted.txt) entered the Grammar queue on 2 January
2027. It reads existing tables and requests one CPU, 2 GiB and five
minutes. It writes no snapshots or backups and has no dependency on
the running simulations. The ID 1924792 in the [preflight](preflight.txt)
came from a scheduling estimate. Only 1924796 was submitted.

The [full suite](suite.log) passed 122 tests. The [isolated run](isolated.log)
repeated 19 of those tests using the files packaged for Slurm.
The [scheduled check](job.sbatch) repeats the two G451 checks
and uses artificial discs to exercise the ten archived SPARC
intervals. The imposed contrast of 0.2 dex tests interpolation.
It has no physical interpretation for G451. At registration this
job was awaiting resources under the scheduler's priority rules.
