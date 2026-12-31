# G451 phases on the level-13 hierarchy

Grammar job 1911390 used the archived lagMUSIC generator at revision `fb3cd8c1a888c1841f1764438cab5b0547f3bdee` to generate white noise through level 12 on the [level-13 G451 geometry](../g451_l13_geometry_1911342/). We preserved the base coordinate shift and the seed for each shared level. The comparison uses the intersection of the two unwrapped coordinate intervals at each level, including the Fourier padding. We evaluated the L2 norm of the noise difference relative to the norm of the original G451 noise before applying the transfer functions.

| Level | Original cube | Candidate cube | Shared cells | Relative L2 difference | Cosine of the two fields |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 256³ | 256³ | 16,777,216 | 0.00% | 1.000000 |
| 9 | 208³ | 208³ | 8,998,912 | 0.00% | 1.000000 |
| 10 | 336³ | 336³ | 37,933,056 | 0.00% | 1.000000 |
| 11 | 576³ | 584³ | 191,102,976 | 3.86% | 0.999255 |
| 12 | 1072³ | 1088³ | 1,231,925,248 | 3.16% | 0.999499 |

The original and candidate files at levels 8 through 10 have identical SHA256 hashes. Expanding the finer patches changes the noise on the shared cells at levels 11 and 12 even with the same seed. The lagMUSIC restart reader checks the cache dimensions. A strict resolution comparison should use the same lower-level geometry, phases and transfer tables for both runs, with extra refinement in the high-resolution run. We will separately verify the density and velocity fields after generating the two initial conditions.

The diagnostic took 294 seconds. Its peak rank RSS was 24.3 GiB. After recording the checksums and confirming the result, the job removed 11.55 GiB of temporary noise from its own run directory. The work directory lists each removed file. The [comparison](comparison.json), [matching hashes](checks.txt), and [Slurm accounting](slurm.psv) provide the check. The artifact manifests refer to the original analysis directory on Grammar.
