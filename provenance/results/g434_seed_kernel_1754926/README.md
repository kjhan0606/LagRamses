# Fresh black hole selection on a controlled octet

The [test generator](../../tools/g434_seed_kernel.py) takes the full
kjhan_quenching routine from the same hashed sink source as build
1752438, plus the leaf candidate tests, seed formula and gas debit.
The serial and threaded mass and debit excerpts must match exactly.
The helper functions for the zoom tracer and chemical densities come
from amr_parameters. The grid, units, particle arrays and deposited local
stellar density are test inputs. The local density and grid stellar mass
are deliberately varied independently to isolate the selection tests.

The code checks the **largest Cartesian component** of the mass-weighted
stellar velocity dispersion across the eight-cell grid. The condition is
strictly above 20 km/s, despite the nearby comment giving 75 km/s. The
grid-average stellar mass density in hydrogen-equivalent units must
also exceed 0.1 per cubic centimetre. Both conditions precede the local
cuts in the [conditional mass calculation](../g434_seed_bounds_1754866/README.md).
Thus an eligible gas mass on its own cannot predict a seed. With equal
particle masses a pair needs a component separation above 40 km/s.
The component test can depend on orientation for anisotropic velocities.

Two stars carry opposite y velocities. The grid and density units make
the total stellar mass numerically equal to its grid-averaged density.
Cases 1–3 straddle the velocity cut. Case 4 lowers the grid stellar
density to 0.09. Cases 5–7 separately set the tracer exactly at the
cut, reduce local stellar density below threshold and increase the
Jeans density above gas density. Cases 8–9 increase the mass cap and
add a common 100 km/s velocity in the last case.

The test excludes candidate competition, existing BH exclusion, stellar
particle deposition, MPI, live sink insertion and subsequent evolution.
Mass entries are dimensionless. Chemical and mask checks concern the
remaining gas fractions only. No feedback strength is inferred.

Grammar 1754926 completed all [nine cases](cases.txt) at ad03254.
Only 3, 8 and 9 passed selection. In case 3 the debit reached the
0.125 cap. In 8 and 9 the available mass set the debit to 0.21875
at a cap of 0.25. The absolute tolerance for mass balance and all
twelve residual gas fractions was 1e-14. Run sha256sum -c results.sha256
here to check the archived products. inputs.sha256 refers to the staged
source tree at the recorded revision.
