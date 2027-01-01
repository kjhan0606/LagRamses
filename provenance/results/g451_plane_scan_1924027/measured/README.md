# Centre and plane dependence of the radial peculiar acceleration

Grammar job 1924027 read both original G451 zooms at redshifts 48.98
and 39. The two [centres](../../g451_peak_search_z39/) at each epoch
are the peaks among all gas cells with a tracer fraction above one
half, including the buffer. The peaks lie 43.32 and 46.15 proper kpc
apart at the two epochs. Each comparison uses the same proper radius
and the same plane in both fields. We subtract the acceleration at
the centre before projecting the stored peculiar acceleration.
The ΛCDM writer saves the field before the next Poisson solve.
No homogeneous background term enters the sign test.

At the ΛCDM peak the median points inward in ΛCDM and outward in
QUMOND for all sampled planes at 8, 12 and 16 proper kpc at both
epochs. The two interleaved sets of 64 azimuths agree with the
128-azimuth sign for every such ring.

At the QUMOND peak the two fields usually point outward. The table
gives the fraction of solid angle with opposite signs at 8 proper kpc
for the two choices of angular quadrature. The last column requires
agreement with both 64-azimuth subsets and uses the full hemisphere
as the denominator for the finer quadrature.

| Redshift | 144 planes | 576 planes | Stable opposite signs among 576 |
| --- | ---: | ---: | ---: |
| 48.98 | 25.39% | 24.67% | 22.51% |
| 39 | 6.10% | 7.25% | 6.99% |

At redshift 39 and 8 proper kpc the ΛCDM field points outward in
every sampled plane at the QUMOND peak. The QUMOND field points
inward in the cases with opposite signs. The fractions describe
the directions of plane normals. The zooms have different source
distributions and gravity laws. Neither galaxy frequencies nor
a force law at fixed mass follow from the comparison.

## Reproduction

Check the [batch outputs](artifacts.sha256) with
`sha256sum --strict -c artifacts.sha256`. Run
`python3 -IsB verify.py | cmp - comparison.tsv` with NumPy available.
The [table](comparison.tsv) includes the fractions for moving the
centre within a fixed field. See the [sampling rules](../../g451_plane_scan_1923916/)
for the order of the signs. The [batch job](../job.sbatch) also
compared the medians at the individual gas spins with the two
prior measurements. The compact arrays exclude the raw snapshots.
