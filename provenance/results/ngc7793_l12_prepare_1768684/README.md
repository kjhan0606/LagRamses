# Preliminary NGC 7793 mass-scale zoom inputs

Grammar job `1768684` completed successfully using revision `6ba7d187fc3d5d16d2b27431f49a3fa499d514e5`. It prepared MUSIC point files and level-12 configurations for three dark-matter parent candidates, but did not run MUSIC or create any IC fields or simulation snapshots. The verified original output is `/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_ngc7793_l12_prepare_1768684`. Its `COMPLETE` marker and result hashes were checked. Copies of the three point files, configurations and transfer diagnostics are included here; the relative transfer-file paths in these copied configurations refer to the original output directory and do not work from this archive alone.

The candidates and selection caveats are documented in [the parent trace](../ngc7793_parent_trace_1768651/README.md). Group 498 passed the same operational screening as groups 487 and 503 but its point list was not originally exported because it ranked third among passing candidates. This job extracted its verified 3-R200c particle-to-cell trace from the archived NPZ and checked that the two-radius IDs are a subset, the cells are unique, the count matches the trace, and the written positions round-trip to the same 256³ cells. The candidate crosses a periodic box face, so the MUSIC region and output mask require an explicit periodic-geometry coverage check before use.

The configurations use a 25 Mpc/h box, z=49, two-fluid ΛCDM, base level 8 and maximum level 12, and the previously recorded random seeds. They reuse validated parent-compatible transfer tables: their maximum relative L2 difference across the sampled k bands is 2.81e-6 between the 100- and 200-sampling tables and 3.07e-7 at old parent-table nodes. These comparisons do not establish a MOND transfer function or a self-consistent MOND cosmology.

| Group | Traced parent cells within 3 R200c | Estimated finest CDM particles within M200c |
|---|---:|---:|
| 487 | 2563 | 4.49 million |
| 498 | 1961 | 4.62 million |
| 503 | 4296 | 4.49 million |

The counts are estimates from provisional DMO halo masses and a level-12 CDM particle mass of approximately 2.49e4 solar masses, assuming all halo CDM is represented at the finest mass. They are not measured counts in evolved galaxies, not star-particle counts and not proof of force convergence or of the requested million particles per galaxy. Gas uses a mesh. Each candidate must undergo actual IC generation, mask/phase verification, evolved contamination checks and radial resolution tests before scientific use. The group 503 and 487 nearby massive-neighbor caveats remain; selection as a representative population must be justified separately.
