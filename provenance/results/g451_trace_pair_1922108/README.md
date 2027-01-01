# Group 451 gas at redshift 99 in the enlarged zoom

The two models share the [same six noise fields](../g451_l13_ic_pair_1912083/).
The [generator log excerpts](music.txt) give the MUSIC power normalization
and the conversion from velocity convergence to peculiar velocity. Each
digest identifies the full log relative to
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/g451_l13_ic_pair_1912083`.

| Model | MUSIC power normalization | Velocity factor | CAMB aH/h | Density power ratio | Velocity power ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 3.02318296354e-11 | 561.24855 | 569.40428 | 0.96245 | 0.93507 |
| QUMOND input | 3.02318319258e-11 | 241.91568 | 241.91568 | 0.96245 | 0.96245 |

Velocity factors have units of km/s per comoving Mpc/h. For each
model we divide the [ΛCDM](../qumond_z99_initial_1758428/comparison.json)
or [baryon-only](../qumond_z99_l13_transfer_1767533/fine_tighter/settings.json)
CAMB value of H at redshift 99 by 100h. Following the
[normalization calculation](../qumond_gr_transfer_sampling_1272228/audit_primordial_normalization.py),
the reference power coefficient is
\(A_0=A_s h^4(h/k_\star)^{n_s-1}/(4\pi)\) with the numerical
pivot in inverse Mpc. For \(A_s=2.1\times10^{-9}\),
\(k_\star=0.05\), \(n_s=0.965\) and \(h=0.6736\),
\(A_0=3.14114238\times10^{-11}\) to the quoted precision.

Each row compares the generator with the reference **at fixed transfer
function in the same model**. The density power ratio is
\(A_{\rm MUSIC}/A_0\). For longitudinal velocity power we multiply
by \([F/(aH/h)]^2\), where \(F\) denotes the logged velocity factor.
The ratios apply before filtering on the zoom grids. The separate
normalizations differ by less than one part in ten million.
The factors above cannot predict the spatial correlation between models.

## Measurement in the traced volume

[Grammar job 1922108](registration.psv) was pending at registration.
The [read-only analysis](../../tools/g451_trace_pair.sbatch) uses one
CPU, 16 GiB and up to 20 minutes, with no snapshots or backups.
The [revision](revision.txt) pins the reader and tests. The analysis
samples 2,015 parent cells at levels 12 and 13 of the same hierarchy.
It first cross-checks the level-12 moments against the independent
[ΛCDM](../g451_shared_ic_fields_1913664/comparison.json)
and [QUMOND](../g451_shared_ic_fields_1913665/comparison.json) measures.
The [earlier statistics](../g451_trace_ic_models_1802002/)
refer to the original level-12 hierarchy. Each comparison subtracts
the mean of each field in the selected region. A second statistic
subtracts the mean in each parent cell, removing relative motions
between parent cells. Both use equal volume weights.
