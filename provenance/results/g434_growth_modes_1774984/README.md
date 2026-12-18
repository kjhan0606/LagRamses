# The gas loss in Group 434 extends to wavelengths below the box size

Grammar 1774984 ran revision e4ccaf37 in 121 seconds. It used four
existing checkpoints at z = 94.52 and 85.87. Both models start with
the same baryonic fields and expansion. The Newtonian run contains
no CDM. The check in gravity.json compares the integration times,
step sizes, total gas masses and presence of a second Poisson solve.

For each of 256³ cyclic shifts we sum the mass in the original 15,116
parent cells. Direct sums at 512 locations agree with the FFT result
and the [previous fractional changes](../g434_growth_pair_1774920/README.md).
QUMOND gives a larger absolute change in the same direction as Newtonian
gravity at 16,143,935 shifts. The signs differ at 510,355 shifts. Only
10,714 shifts show a greater fractional loss than the registered site
in QUMOND, and 8,879 do in Newtonian gravity.

## Contributions at the registered position

Values below are changes in units of 10⁻⁶ of the mass expected for
that volume at the initial box mean, so the contributions add linearly.
The denominator differs slightly from the local starting mass used for
the fractional loss ratio of 8.58. The first band contains the box
mean and six fundamental wavevectors. The box spans 25 Mpc/h.

| Model | All modes | Mean and fundamental | Shorter waves | Shifts with a more negative short-wave term |
|---|---:|---:|---:|---:|
| QUMOND | −337.375 | −220.861 | −116.514 | 11,249 |
| Newtonian baryons | −39.317 | −38.860 | −0.458 | 4,611,520 |
| QUMOND minus Newtonian | −298.057 | −182.001 | −116.056 | 11,191 |

Shorter waves account for about 39% of the signed difference here.
The [initial gas contrast](../g434_all_translations_1774601/README.md)
had a much less exceptional short-wave contribution. Initial contrast
and subsequent mass change are different observables. Filtering the
evolved fields leaves nonlinear coupling between modes in the result.
It cannot predict evolution from initial conditions lacking long waves.
The translations overlap and the refinement varies with position.
Their ranks are descriptive. The result does not demonstrate collapse,
a converged force at an AMR boundary or a rotation curve.

## Continuation to z = 65.58

Grammar 1774967 checks a Newtonian restart from 1766352 without dumps.
On success, 1774968 advances 123 synchronized steps of 0.085 to step
195, using runner d9005183 and the same binary from build 1764118.
The two effective decks are under /gpfs/kjhan/RAR_QUMOND/runs/
in qumond_g434_sources_1774967 and qumond_g434_sources_1774968.
Each has noutput=1, aout=1.1, tout=1e100 and fbackup=1000000000.
The pilot uses foutput=1000000000 and the continuation foutput=195.
One new HDF5 checkpoint should take 15.43 GB, with 24 GiB reserved
as the run budget. Free space before submission was 184973940228096
bytes. Job 1774999 compares native AMR fields to QUMOND 1765639.
Job 1775005 repeats the wavelength decomposition. Both require
1774968 to finish successfully. These are pending measurements.
