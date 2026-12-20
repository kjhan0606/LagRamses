# Testing a QUMOND predictor after mesh refinement

Revision 3f207cf5 adds `RAR_QUMOND_REGRID_SECANT=1` to the existing
`RAR_QUMOND_REGRID_GUESS=1` and `RAR_QUMOND_SECANT_GUESS=1` options.
It is off by default. A mesh change resets the two published times
to the same endpoint. For the next solve we can still estimate a
change in each potential from the difference over the preceding
interval. The code maps both differences using the same spatial
matches and parent interpolation as the potentials. It stores the
result in temporary arrays. Neither the source nor the published
force history changes. The code discards this estimate after one
attempt, including a refresh of the source at the same time.
The next interval must be positive and at most twice the old one.

[Grammar 1798137](results/peak_delta_build_1798137/) built the runtime
and passed the fixed-epoch tests with and without FFT preconditioning.
We then used four MPI ranks with 4 GiB each on levels 3 through 5.
Both arms used the same executable. The candidate alone used the
new option. The comparison included every leaf at every publication.
We checked the step, time, leaf count, cell positions and widths
before computing volume-weighted relative L2 differences.

## Changes to the mass distribution

Grammar 1798158 completed both stellar calculations. Its analysis
failed because it required at least two predictions. All seven
mesh changes were followed by a source update at the same time.
The code therefore discarded all seven estimates. We kept the
original failed job and checked its outputs separately in the next
analysis. This fixture exercises the veto. It includes cooling,
stellar feedback and enrichment.

## Gas test

Grammar 1798180 stopped before evolution because this build requires
an explicit stellar enrichment group even when PIC is off. We supplied
the required group with all channels disabled. The gas test uses
cooling and UV heating, with no particles, stars or metals. Both tests
exclude sinks, dust and radiation transport.

Grammar 1798188 verified the stellar veto. All five differences were
zero across 24 publications and the two solves together took 339
iterations per arm. The gas pair in that job used ivar_refine=0 and
never changed the initial mesh. The analysis rejected it. Without
stellar PIC the gas density criterion in flag_utils.kjhan.f90 uses
ivar_refine < 0. We selected −1 with mass thresholds 64 and 8 for
the subsequent pair.

The stellar decks were
`/gpfs/kjhan/RAR_QUMOND/runs/peak_delta_pair_WVjaSYou/control/effective.nml`
and `/gpfs/kjhan/RAR_QUMOND/runs/peak_delta_pair_WVjaSYou/candidate/effective.nml`.
The corrected gas decks were
`/gpfs/kjhan/RAR_QUMOND/runs/peak_delta_pair_KarUjvIf/control/effective.nml`
and `/gpfs/kjhan/RAR_QUMOND/runs/peak_delta_pair_KarUjvIf/candidate/effective.nml`.
Each pair used eight steps, noutput=1, aout=1.1, tout=1e100 and
foutput=fbackup=10⁹. Each had 8 GiB for diagnostics. GPFS reported
91 TiB and 90 TiB free respectively. Neither pair scheduled any
reachable snapshots or backups.

## Results and limits

[Grammar 1798211](results/peak_delta_pair_1798211/comparison.json)
verified three mesh changes and three predictions. Each used a
time interval ratio of one. The two solvers together required 47
iterations at these three times for the control and 43 for the
candidate. Across all 12 publications the totals were 185 and 181.
The largest relative differences were 3.21 × 10⁻¹⁰ for acceleration
and 7.98 × 10⁻¹⁵ for density. Peak solver residuals were below 10⁻⁹.
The [stellar check](results/peak_delta_pair_1798211/stellar_guard.json)
also passed on reanalysis. Both tests produced zero snapshots and
backups.

This synthetic example saved four iterations. Its timings do not
establish a speedup in a production zoom. The comparison measures
differences between two initial guesses at fixed tolerance. It cannot
measure the absolute force error at refinement boundaries. Keep the
option off in production pending a representative timing and memory
test with enough eligible endpoints.
