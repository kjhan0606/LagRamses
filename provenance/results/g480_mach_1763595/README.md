# Initial gas speeds and pressure scale in the Group 480 zoom

The [analysis](../../tools/g480_mach.py) uses the z=99 two-fluid GRAFIC inputs verified by [the L11 audit](../g480_reaudit_1762967/README.md) and the [instrumented run](../g480_pfix_run_1763411/README.md). The log reports T/μ = 132.69928358 K. No ic_tempb field was supplied. The reader sets the temperature perturbation to zero and initializes pressure proportional to the local density. This is a spatially uniform temperature per mean molecular weight at input. Use gamma = 5/3 and the values of kB and mH in the compiled cooling module to obtain the sound speed.

## Velocity normalization

At the GRAFIC starting epoch the linear growth ratio is unity and vfact(1)/vfact(level) reduces to a/H0. With unit box coordinates the reader scales a velocity by a/(H0 × 2^level × dx_ini). Converting back to km/s multiplies by H0 × L/a with L the comoving box length in Mpc. The [conversion factors](units.json) check this cancellation with the stored cell widths. This calculation tests the expected reader normalization. It does not measure velocities after refinement or establish the absolute normalization of the CAMB transfer file.

The source at 56bc54a3 is patch/lagRamses/init_time.kjhan.f90 lines 473 and 529–567, patch/lagRamses/init_flow_fine.f90 lines 435–464 and 539–545, patch/cuRamses/units.f90 and patch/cuRamses/cooling_module.f90 lines 35 and 41.

## Scope

The [table](scales.csv) covers each raw rectangle separately and the subset marked by a unit refinement tracer. Nested rectangles overlap. Do not sum across levels. Speeds use gas mass weights. Dispersion removes the three-component mean velocity of each selection. The kinetic to thermal ratio uses the uncentered three-dimensional rms speed. Normal jumps use one equally weighted forward difference per face with both sites in the selection. Only the full L8 domain wraps periodically. Negative jumps below minus the sound speed mark convergence along one coordinate, not necessarily a shock. A uniform bulk velocity changes the kinetic ratio while leaving these jumps unchanged.

Grammar 1763595 at 6940482c returned a sound speed of 1.35626 km/s and unity conversion at all four levels to double precision. In the marked samples the rms speed is about 29.7 km/s, corresponding to a kinetic to thermal ratio of 266–268. Removing bulk motion gives 18.0–18.1 km/s. The rms normal jump drops from 1.253 sound speeds at L8 to 0.244 at L11. The fraction of converging pairs with differences exceeding one sound speed falls from 20.28 percent to 0.00204 percent. The pair separation changes by a factor of eight and the mask changes slightly between levels. This is a scale comparison, not convergence at fixed separation.

The initial thermal component is small relative to bulk kinetic energy. These ratios alone do not identify an energy error in a flux calculation. The [pressure replacement test](../g480_pressure_1763460/README.md) measures actual energy changes during evolution. Verify archived files with `sha256sum -c artifacts.sha256`.
