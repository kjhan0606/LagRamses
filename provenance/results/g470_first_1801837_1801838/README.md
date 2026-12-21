# First hydrodynamic steps for Group 470

The simulations start at redshift 99 from the [paired initial conditions](../g470_seed_pair_1801818/). The initial tracer marks 35,144,280 finest cells including the padding around the selected Lagrangian region. The region itself contains 9,560,064 finest cells. The gas integral uses the initial density on all marked cells and the cosmological baryon fraction of each model. The mass comparison checks how the native hydro reader maps the GRAFIC gas and tracer into RAMSES.

| Model | CDM particles in full box | Relative tagged gas mass difference |
| --- | ---: | ---: |
| ΛCDM | 55,746,244 | -1.669e-08 |
| Baryon-only QUMOND | 0 | +2.426e-08 |

The density floor changes no marked cell in either model. The maximum relative QUMOND solver residual is 7.45e-10. ΛCDM records the gas inventory before AGN feedback and QUMOND after the gas update. The comparison above checks the integral against each model’s own input. A local force measurement requires a separate spatial convergence test.

## Matched epochs

| Stage | QUMOND | ΛCDM | Measurement |
| --- | ---: | ---: | --- |
| First native gas step | 1801838 | 1801837 | Initial gas and particle inventory, zero snapshots |
| First common redshift | 1802164 | 1802165 | QUMOND coarse step 160 and ΛCDM at the measured scale factor |
| Second common redshift | 1802776 | 1802777 | QUMOND coarse step 320 and ΛCDM at the measured scale factor |

The scheduled continuations start from model-specific verified checkpoints. Each writes one new checkpoint and checks gas, tracer, and particle inventories across restart. Job 1802169 measures gas mass in the original 2,334 parent cells at the first epoch. Job 1802864 compares the second epoch with the first in the same fixed comoving cells. Job 1802862 applies the same comparison to Group 451. These are measurements of gas mass in an initially selected volume. A halo census and a rotation curve require a formed galaxy.

Each subdirectory contains the original checksum lists. Paths in the lists resolve relative to the run directory in policy.txt. The full logs, executable, and GRAFIC inputs remain on Grammar.
