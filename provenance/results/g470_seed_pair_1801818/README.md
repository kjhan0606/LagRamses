# Matched initial conditions for Group 470 at redshift 99

Grammar job 1801818 finished in 2 h 34 min 47 s. The zoom targets the Lagrangian region of Group 470 in the collisionless parent selected using NGC 1744 photometry. The two MUSIC realizations use the same five white-noise grids (levels 8 through 12). The shifted base grid reproduces all 16,777,216 parent samples exactly. The models apply distinct transfer functions. The baryon-only QUMOND arm uses the project's phenomenological initial spectrum.

The refinement flags agree cell by cell across models at every level. All 2,334 traced parent cells contain their full set of 4,096 fine cells. At level 12 the mask marks 35,144,280 cells, including the 9,560,064 in the trace. Across the full finest input rectangle, the minimum gas density contrast is −0.56760 for ΛCDM and −0.00017917 for QUMOND. These minima refer to the initial density fields. A rotation curve requires an evolved galaxy.

The field checksums refer to the outputs under the original Grammar run directory in policy.txt. The staged native-reader inputs and the matched density and velocity analysis have jobs 1801820 and 1802003, respectively. The native first-step jobs are 1801837 (ΛCDM) and 1801838 (QUMOND). The [earlier species comparison](../g470_trace_ic_species_1802442/) used only the ΛCDM output.

## First hydrodynamic steps for the two elongated regions

| Region | Compact input staging | ΛCDM first step | QUMOND first step |
| --- | ---: | ---: | ---: |
| G487 | 1802634 | 1802683 | 1802685 |
| G503 | 1802635 | 1802686 | 1802694 |

Each first step requires successful staging of both models for its region. Within a region QUMOND waits for the ΛCDM job to exit so that the two readers do not hash large inputs concurrently. The first steps use lagRamses revision afff7ddc, save zero snapshots and backups, and check the initial gas tracer and dark matter census. See the [compact-mask trial](../g451_compact_first_1802604_1802605/) for the completed Group 451 control.
