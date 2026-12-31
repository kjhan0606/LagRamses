# Common initial fields for the G451 resolution comparison

The L12 control points to native levels 8 through 12 of the same L13 GRAFIC hierarchy. The density, velocity, CDM and passive tracer files remain byte-identical to the shared inputs. The terminal level uses a zero refinement map for initialization. The zero mask leaves the passive tracer intact and suppresses requests from the GRAFIC map to create L13 children. The hydrodynamic namelist governs subsequent adaptive refinement.

Grammar job 1911436 tested the procedure on the existing [ΛCDM](../lcdm_peak_l13_ic_1772684/) and [QUMOND](../qumond_peak_l13_ic_1768731/) L13 peak initial conditions. Both comparisons used all 3,764,250 parent cells with eight marked children. For the gas mass we compared the stored L12 density with the volume average over the eight L13 children. The momentum calculation weights each velocity by its local density. Momentum differences are the largest relative L2 difference among the three components.

| Model | Fractional gas mass difference | Relative L2 difference in density contrast | Maximum relative momentum difference |
|---|---:|---:|---:|
| ΛCDM | -4.08e-13 | 2.69e-8 | 1.13e-4 |
| QUMOND | -6.55e-15 | 2.34e-8 | 2.73e-8 |

The probe tested the input files and masks only. The actual G451 input job 1911440 waits for the successful L13 pair 1911419. The job checks the same statistics on the G451 fields and writes two L12 views for the subsequent reader stages. The [comparison](comparison.json) reports the archived probe. The [Slurm records](slurm.psv) identify the completed probe and the new dependency.
