# Initial accelerations in the spherical zoom at z = 99

Grammar [1800603](results/peak_ellipsoid_pair_1800603/summary.json)
compared 140,544 common cells before the first hydro update.
The [measurement plan](peak_ellipsoid_plan_2026-12-21.md) specifies
the mask, sampling phase, builds and namelists. The common sample
has 17,568 groups of eight siblings on L14. The cell width is
90.44 physical pc. We excluded 11,576 extra ΛCDM buffer cells.

## Measured RMS acceleration in m s⁻²

| Subtracted mean | QUMOND gas (Q) | Newtonian gas (N) | ΛCDM (L) | Q/N |
|---|---:|---:|---:|---:|
| None | 3.2281e-12 | 1.8418e-13 | 4.2554e-11 | 17.53 |
| Entire sample | 1.3544e-12 | 5.4249e-14 | 2.1483e-11 | 24.97 |
| Each group of eight | 1.1601e-14 | 4.7012e-16 | 4.2243e-13 | 24.68 |

Q and N have identical gas inputs. Q changes the amplitude of the
acceleration across a cell. The sign of the discrete compression
agrees between Q and N in all sampled groups. The ratio of the two
RMS values within groups varies from 24.09 at the edge to 25.37
in the interior. These are spatial statistics in one realization.
A change with distance from the mask could arise from a change in
the physical field or from the refinement boundary.

With the sample mean removed, the RMS of Q − L is 2.110e-11,
that of Q − N is 1.300e-12 and that of N − L is 2.147e-11.
The signed projection of Q − N onto Q − L divided by the squared
norm of Q − L is −0.0157. The terms partially cancel. The large
difference from ΛCDM already appears in the Newtonian comparison.
The runs differ in matter content, transfer functions and expansion
history. We cannot infer a gravity parameter from this contrast.
The gas-only model assumes a GR transfer on a Λ background. The
measurements precede galaxy formation and do not measure the RAR.

## Execution record

[L 1800449](results/peak_tier_first_l_1800449/),
[Q 1800450](results/peak_tier_first_q_1800450/) and
[N 1800460](results/peak_tier_first_n_1800460/) reached
a = 0.01000222816632185. No snapshots or backups were written.
The N MPI step exited successfully. The batch footer expected
the input label q after the simulation had verified the output
label n. Slurm recorded a failure and cancelled dependent job
1800490. Recovery 1800598 stopped on the failure marker. Its
error handler wrote the line number into the empty marker in
the N directory. The [status record](results/peak_tier_first_n_1800460/status.txt)
documents that change. No original simulation data or logs changed.

We corrected the label check and confined error output to each
job's own directory. Job 1800603 checked the failure history and
repeated the audits before comparing the fields. The [control
audit](results/peak_ellipsoid_pair_1800603/replayed_control.json)
accompanies the measurements. The failed Slurm record stands.
The next comparison must check how the enlarged geometry changes
the input fields at fixed positions before attributing any change
in acceleration to the solver.
