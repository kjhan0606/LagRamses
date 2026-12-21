# Gas perturbations in the Group 470 zoom at redshift 99

We compared the same 9,560,064 finest cells in the two realizations of the [Group 470 initial conditions](../g470_seed_pair_1801818/). We weight each cell by volume and subtract the mean density contrast or bulk peculiar velocity separately in each model. The velocity rms combines the three Cartesian components.

| Quantity in the traced volume | ΛCDM | Baryon-only QUMOND input | QUMOND / ΛCDM | Spatial correlation |
| --- | ---: | ---: | ---: | ---: |
| Gas density contrast, rms | 0.0898253 | 0.00000944631 | 0.000105163 | 0.02306 |
| Gas peculiar velocity, rms (km/s) | 9.79575 | 0.0223223 | 0.00227877 | 0.51137 |

The initial density contrast has a much smaller amplitude in the baryon-only model in both Group 470 and [Group 451](../g451_trace_ic_models_1802002/). The centered velocity correlation changes sign between the regions, from −0.540 in Group 451 to +0.511 in Group 470. Both regions come from the same parent box. The correlations describe local gas fields at the chosen initial epoch.

The QUMOND realization uses a baryon-only transfer function computed in GR. The comparison includes differences in the initial gas perturbations before any modified-gravity evolution. A comparison at fixed baryon fields and background isolates the dependence on the force law.
