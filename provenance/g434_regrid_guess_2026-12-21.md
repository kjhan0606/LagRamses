# Does remapping the potential change the gas in Group 434?

The [reference calculation](g434_timeout_recovery_2026-12-19.md) used
16 ranks and minmod with HLLC. It followed steps 276 through 283 with
adaptive refinement in expanding gas. The solver started fresh after
each change of mesh. The two Poisson equations took 5,210 iterations
in total. They took 2,789 of those iterations immediately after a
regrid (53.5 per cent). The fraction of elapsed time can differ.
Neither stars nor sinks formed during the interval.

## Isolated build and control

[Grammar 1797569](results/g434_guess_1797569/) reproduced the binary
from 1796094 byte for byte, including the expansion and transport
diagnostics. The [build](tools/g434_guess_build.sbatch) inserts the
initial vectors from 59f6b7e1 in the runtime from dc1f2173. It relinks
only that object against the same inputs. The manufactured refinement
test reproduced the original transcript exactly. This checks the link
and the flags. The evolving test below checks the initial vectors.

[Grammar 1797595](results/g434_guess_compare_1797595/comparison.json)
compared the reference with itself. All reported differences vanished.
Requiring the same log to show eight remapped solves failed as expected.
The comparison uses the corrected audit 1797421 for the grid inventory.
The old census 1796111 still supplies the independent centre catalogue.
Its original analysis predates the check of coarser cells.

## Submitted experiment

Grammar 1797575 uses bcababdf and
`/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_expansion_2I00OCZw/effective.nml`.
Its SHA-256 is fe8362c7d625d92e6b3ae43cd22b7ede3abc1e98f2781889cba1ba28032d52d2.
It matches [1796115](results/g434_patch_audit_1797421/effective.nml).
Both read the same 15,605,397,360-byte checkpoint 6. The diagnostic ends
at step 284. The dummy output is at a = 1.1 and t = 1e100 with noutput = 1
and both periodic counters at 1e9. No new dump or backup is scheduled.
The allowance for logs and the binary is 4 GiB. Free space at staging
was 110,077,629,431,808 bytes. The shared request is 16 ranks with
20 GiB each for at most eight hours.

[Comparison 1797601](tools/g434_guess_compare.py) runs after success
of 1797575 using 5d320229. It checks all eight guess markers against
the positions and epochs of the 25 gravity publications. The comparison
reports the change in the number of leaves, selected centres and scores,
gas mass and energy, and the RMS amplitude of the force. It compares
density and internal energy at the same 57 coordinates and steps after
transport. The first sample precedes remapping. Seven sets of eight
children probe accumulated effects. The final solve has no subsequent
transport in this interval. The RMS comparison cannot establish
pointwise agreement of the fields. Timing also depends on rank placement.
Check the measured differences before extending to a saved restart.
Neither job authorizes a change to the production default.

## Outcome of the eight regrids

[Grammar 1797601](results/g434_guess_compare_1797601/comparison.json)
verified the run identity and compared the finished 1797575 with
1796115. The input checkpoints, namelists, time steps and final scale
factors agree. The largest relative solver residual was below 1e−9 in
both calculations.

| Quantity | Fresh solve | Remapped initial guess |
|---|---:|---:|
| Iterations after mesh changes | 2,789 | 1,488 |
| Total iterations | 5,210 | 3,909 |
| Sum of reported step times in seconds | 14,658.11 | 10,265.43 |

The change saved 1,301 iterations, about 47 per cent after regridding
and 25 per cent overall. The recorded step times fell by 30 per cent
in this pair. Rank placement and communication can affect these times.

All eight leaf counts, level 13 cooling counts and selected centres
agreed. The gas mass agreed to the precision of the log. Gas energy
differed by 1.17e−13 in relative terms. The largest fractional change
in the rms force was 2.18e−12 or less. Across the 57 samples, the
largest relative changes in density and thermal energy were 7.01e−11
and 2.81e−10, respectively. Neither run produced stars or sinks.

This supports testing remapping across a saved restart. The interval
contains only seven transport updates after a remap and does not test
the local force error at a disc radius. Leave the production default
unchanged pending a comparison of the fields and a restart check.

## Position-matched force measurements

The gravity-work logs also contain the vector used in the gas momentum
update at the minimum of the transported internal energy density on each
occupied level of each rank. [Grammar 1804429](results/g434_local_force_1804429/)
paired the accelerations by cell position, level and time. Across 343
measurements after the first regrid, the median relative vector
difference was 8.05 × 10⁻¹¹ and the largest was 7.26 × 10⁻⁸.
The local comparison samples seven subsequent updates and contains
seven measurements at level 13. It measures solver sensitivity in
expanding gas before a disc forms.
