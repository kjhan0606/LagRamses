# Pressure-rescue experiment and next transport test

Grammar job 1768381 completed native evolution from coarse step 311 through
849, crossing the original negative-pressure failure at step 836. However,
the runner rejected the result according to its predeclared correction limits
and Slurm recorded FAILED. Job 1768480 independently archived all 539
correction records and verified that no new simulation dump or backup appeared.

The correction first affected two cells at step 836; at step 837 it affected
30 cells, exceeding the diagnostic limit of 1e-6 of 256^3 cells. The maximum
was 5,406 cells (fraction 3.22223e-4), with 27,388 cell-step corrections in
total. The maximum per-step added code-energy fraction was 1.31788e-7,
below the energy limit, and the recorded internal energies were positive.
The increasing correction count prevents accepting this pressure rescue for
the next stage. No new checkpoint was produced. The existing checkpoint link
is an input to the run.

Following the earlier Astra review and measured work-shadow result, the
separate `qumond_split_old_work` experiment applies the old half-step momentum
impulse and its kinetic work evaluated using the pre-flux state. The uniform
first-order LLF face predictor already uses that impulse. The new source
updates momentum and total energy consistently with the pre-kicked state,
without pressure rescue. It preserves the native force publications and new
half kick, requires an unrefined 3D mesh and the original source mode, and
rejects nonpositive internal energy. The diagnostic records each rank's
minimum updated internal energy and work. The test starts from the archived
step 810 checkpoint and requests 40 steps through the same failure epoch,
without additional dumps. A successful result would justify further testing
of AMR reflux, reconstruction, and source coupling, not establish production
galaxy-formation readiness.
