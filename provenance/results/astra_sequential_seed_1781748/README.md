# Sequential QUMOND black hole formation on a small adaptive mesh

[Build 1781718](build/revision.txt) compiled 130ec4f0 with 19 hydro
variables and eight smoother corrections. The earlier build 1781699
predates the phase-space and AGN reservoir checks. All evolution below
used 1781718. [Grammar 1781748](accounting.txt) ran on grammar010 with
one thread per MPI rank. The positive branches were a four-rank run
of eight synchronized steps, a four-rank restart from step 4 and a
single-rank run from the same input. Only the four-rank cases wrote
snapshots, at steps 4 and 8 and at restarted step 8. There were no backups.

The test enables RAR_QUMOND_SEQUENTIAL_SEED=1 in the fresh dual-tracer
composite path. The gas fields and [effective inputs](continuous/effective.nml)
come from the small 1776598 test, with r_gal reduced from 4000 to 800
and the stop set to step 8. The small-box star formation settings
(n_star 0.01, eps_star 0.3) encourage early activity. No sink was inserted.
The old roster finishes accretion and feedback first. A second tree pass
can admit one site per common endpoint, taking the densest eligible
site on the finest eligible level, then breaking ties in x, y, z order.
Only future intervals can feed that seed. The code checks that previous
IDs, masses, coordinates, velocities, dMsmbh, Esave and radiative and
mechanical pending reservoirs survive the pass. Source-mode bit 64
distinguishes these restarts from the earlier single-seed calculation.
The FoF merger guard remains active.

## Measured results

* [Run summary](summary.json) shows no births at zero-based coarse indices
  0 and 1, eight candidates at 2 and one at 3. IDs 1 and 2 formed at
  indices 2 and 3. The step-4 checkpoint contained both. The four-rank
  run accumulated 18,981 donor records. Maximum absolute drift in gas,
  stars, physical black holes and the mass equivalent of radiative loss
  was 1.33e-15 in code units. The single-rank value was 2.66e-15.
* [Independent receipt analysis 1781802](receipts/report.json) found
  retained mass 2.30916e-11 for ID 1 and zero for ID 2 during interval
  3. Both accreted in interval 4. The maximum component discrepancy
  between removed gas momentum and the second seed momentum was
  1.14e-20 or less. The 151 AGN deposits summed to 1.00263e-10 in
  code energy units. The gas energy increment during feedback at
  index 3 was 1.08710e-11, with only ID 1 present. These measurements
  cover the source operations and do not certify global energy closure.
* [Restart comparison](restart.json) found 65 stars and total black
  hole mass 8.15885558e-9 in both step-8 outputs. Relative to each
  continuous field's peak absolute value, the maximum differences
  across all hydro fields and acceleration components were respectively
  5.06e-11 and 6.99e-14 or less. IDs and mesh topology matched.
* **1781748.3 failed as required.** The [capacity test](capacity/guard.txt)
  set nsinkmax=1 and demanded explicit rejection of a second eligible
  seed before its gas debit. The wrapper required this exact diagnostic,
  a nonzero exit, no successful run marker and no dumps for this branch.
* [1781760](edges/test.log) tested extracted production distance and
  ordering code on four MPI ranks on grammar014. It excluded a candidate
  at x=0.01 near a periodic neighbour at x=0.99. Rotating ownership
  retained the same lexicographic winner of a three-way density tie.
  It also checked a fully excluded set. These edge cases were isolated
  from the live evolution.

This experimental policy delays other eligible sites. Simultaneous births,
mergers, inter-node transport, physical calibration and a matched full
galaxy zoom remain unverified. The default path still uses the original
single-birth window. The files named artifacts.sha256 refer to full GPFS
job directories under /gpfs/kjhan/RAR_QUMOND, while local.sha256 covers
this compact archive. Keep the HDF5 checkpoints available for follow-up
restart and catalogue comparisons.
