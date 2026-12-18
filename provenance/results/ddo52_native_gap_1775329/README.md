# DDO 52 with the compiled lagRamses composite gravity solver

Grammar 1775315 (8ee17a54) built a native octree from each prescribed
density mesh and checked every leaf centre and level. The test links
the verified 1775113 build of qumond_composite. It solves two periodic
Poisson equations with a conservative phantom source and no external
field. Both residuals had to be below 1e−9 and the relative net phantom
mass below 1e−12. The earlier attempt 1775310 stopped at MPI startup.
The working launcher uses srun with PMI2.

We measured the median inward acceleration over 4096 azimuths at 36,
72 and 108 arcsec and computed V = sqrt(R g). Two H I maps and four
refined volumes give eight settings at each finest spacing. The 64 kpc
box has an 8³ base grid. The labels 128, 256 and 512 refer to equivalent
uniform resolution. The peak native count is 555,920 leaves.

| Finest spacing (kpc) | Maximum QUMOND speed difference from sparse AMR | From uniform grid at identical density |
|---|---:|---:|
| 0.500 | 1.30e−9 or less | 1.758% |
| 0.250 | 1.55e−9 or less | 0.513% |
| 0.125 | 1.81e−9 or less | 0.503% |

The sparse reconstruction shares the density and ring sampler. Agreement
tests the discrete gravity operator. The flat trend in the last column
does not establish a continuum error bound. The uniform grid uses the
same leaf averages. Direct sampling of the input map is a third control.

Grammar 1775329 (c1aacf51) recomputed all paired comparisons. The
statistic is log10 g at the middle ring minus the linear interpolation
in log10 radius between the other two rings. Positive differences would
indicate a larger middle excess in QUMOND. At 0.125 kpc we find

| Reference | Settings | QUMOND minus reference (dex) | Largest change from mesh alone (dex) |
|---|---:|---:|---:|
| Empirical RAR | 8 | −0.01971 to −0.01833 | 0.000709 |
| NFW | 72 | −0.05677 to −0.04633 | 0.001165 |
| DC14 | 72 | −0.08693 to −0.04697 | 0.001164 |

The sign holds at all three spacings. These are repeated choices for
one galaxy with prescribed halo profiles. No measured velocity enters
the comparison. Neither observed model preference nor live halo
response follows. This test does not evaluate AMR time evolution.

[Native ring speeds](../ddo52_native_1775315/) · [Paired values](native_pairs.csv)
· [Earlier spatial and angular tests](../ddo52_dense_gap_1753895/README.md).
Run sha256sum -c artifacts.sha256 in each result directory. The input
manifests refer to /gpfs/kjhan/RAR_QUMOND/analysis under the same names.
