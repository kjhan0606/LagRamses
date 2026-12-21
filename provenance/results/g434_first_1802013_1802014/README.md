# Group 434 hydrodynamic initialization at redshift 99

The native ΛCDM reader counted 79,263,255 CDM particles in the full simulation volume, in agreement with the initialized hierarchy. The baryon-only QUMOND reader counted zero. The tag covers 57,732,488 initial finest cells, including padding around the 8,994,816 finest cells in the [traced region](../g434_seed_pair_1802010/).

| Model | Expected tagged gas mass (code units) | Measured | Relative difference |
| --- | ---: | ---: | ---: |
| ΛCDM | 0.00013218019967 | 0.00013218019747 | −1.6692e-8 |
| QUMOND | 0.00083979819107 | 0.00083979821145 | +2.4261e-8 |

Each expectation integrates that model's own initial gas density and uses its own baryon fraction. The density floor changed zero tagged cells. The measurements use the native inventory before AGN feedback in ΛCDM and after the first gas update in QUMOND. The largest reported relative QUMOND solver residual was 7.87e-10. Neither job wrote a snapshot or backup. The counts do not describe an evolved halo. Grammar jobs 1802013 and 1802014 completed in 11 min 25 s and 10 min 59 s, respectively. The original manifests, including the raw MPI rank logs, were verified in the run directories listed in each policy.txt.

QUMOND job 1803416 is eligible after both first steps. The paired ΛCDM job 1803417 targets its measured scale factor. Job 1803499 will measure density in the fixed traced cells. The two restart checkpoints (1803525 and 1803527) and the second analysis (1803681) extend the comparison to another matched epoch. Each model uses its own cosmological transfer functions and expansion history. An early numerical match to the initial mass is a prerequisite for, and does not measure, later gas accretion, star formation or a galaxy's rotation curve.
