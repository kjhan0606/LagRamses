# Group 434 refinement history at a virtual restart

Grammar job 1798451 replayed the level-12 refinement criterion from
[1796115](results/g434_patch_audit_1797421/summary.json) at step 280.
The diagnostic accumulates centre positions across updates. A new
process starts with an empty list. The diagnostic does not serialize
this list in the RAMSES checkpoint.

All 16 rank logs agreed on 18 centres before step 280. No rank selected
another centre during that step. The history came solely from earlier
steps. The independent census at 276 supplied the reference coordinates.
The [test](tools/g434_mask_replay.py) expanded each position by two cells
along each axis and combined the overlapping regions.

The [Fortran fixture](tools/g434_mask_replay.f90) called the compiled
mark_union routine from build 1796094 on 4096 cells with initial flags
set to zero. With no history it marked zero parents. After [restoring
the centres](tools/g434_mask_restore.f90) it marked all 322 expected
parents with no extra or missing coordinates. The archived step also
added 322 flags. Six malformed or mismatched inputs failed the test.
See the [results](results/g434_mask_replay_1798451/summary.json)
and [inputs](results/g434_mask_replay_1798451/inputs.sha256).

This local test does not measure hydrodynamic restart accuracy. Its
centre file represents a virtual split. It has no associated saved
state. Do not use this file to initialize a different step or run.
For a saved split, bind the exact pre-step list, checkpoint digest and
epoch in one verified manifest. Restore the list on every rank before
the first new sample. Compare the first regrid and the transported gas
state with a continuous integration. The existing diagnostic stops at step 284.
No production solver, output schedule or live job changed during the test.

## Testing a saved split at step 280

Grammar job 1798477 (03e6ba94) starts from the verified step 276
checkpoint and evolves through step 284. This repeats the zero-start
QUMOND calculation with one change to the namelist. Setting foutput to
280 requests output 00007 before transport at 280. The comparison then
has four continuous updates. The run uses the expansion diagnostic from
1796094, a step cap of 0.085, HLLC with minmod slopes, AMR levels 8 to
13 and the original cooling, stellar, enrichment and sink settings.
This is a baryon-only zoom in the adopted Lambda background. Enabling
the source modules does not establish that stars or sinks formed.

The [save audit](tools/g434_save280.py) checks the header, time and
source generation against the log and the preceding checkpoint.
The existing reader checks all 18 fields and the leaf energy. The
centre list comes from the new rank logs through step 279. The replay
must also show that no new centre appeared at 280. The run records
the checkpoint manifest and the centre file together in split.sha256.

[Build 1798488](results/g434_resume280_1798488/test.log) reproduced
the original executable before adding the [diagnostic resume
routine](tools/g434_resume280.f90). In an MPI fixture all 16 ranks
restored 18 centres exactly once. Each rank sampled four times without
adding a centre. This fixture used empty local grid lists. It exercises
the distributed calling sequence separately from the earlier marker
test. In [control 1798499](results/g434_r280_check_1798499/control.json),
the [comparison](tools/g434_resume_compare.py) measured zero differences
against the same four archived steps. It detected a 0.1 percent
perturbation to one total energy density and rejected missing flags.

[Job 1798507](tools/g434_resume280.sbatch) depends on success of 1798477.
It checks the parent manifests and loads output 00007. The comparison
checks level counts, the first and subsequent refinement decisions,
source clocks and mass. It measures changes in global energy, 13
force RMS values including the initial field, and density, momentum
and internal energy in the same eight children at four successive
steps. These diagnostics cannot establish pointwise field agreement
or convergence at other locations. Interpret the differences before
using the method beyond this interval. Neither submission certifies
a successful restart or releases a later production calculation.

Both jobs use 16 shared CPU ranks with 20 GiB each. The output clocks
are noutput = 1, aout = 1.1, tout = 1e100 and fbackup = 1e9.
The target scale is outside this short interval. The effective inputs are

- `/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_expansion_T7GKETnq/effective.nml`
  (nrestart = 6, nstepmax = 284, foutput = 280, eight hours maximum).
  One HDF5 dump is expected, about 15.6 GB based on output 00006.
  Budget 28 GiB including logs. Staging free space was 102.2 TB.
- `/gpfs/kjhan/RAR_QUMOND/runs/g434_resume280_vY9YJOIw/effective.nml`
  (nrestart = 7, nstepmax = 284, foutput = 1e9, six hours maximum).
  No new dump or backup. Budget 4 GiB. Staging free space was 101.5 TB.

## Measured overlap after loading the saved split

Grammar jobs 1798477 and 1798507 completed. The second run loaded the
step-280 checkpoint and reproduced the refinement decisions across steps
280–283. The reported total mass and force RMS agreed at the precision
of the logs. The largest fractional difference in total energy was
2.22 × 10⁻¹⁶. In the eight sampled child cells, the largest fractional
differences after transport were 3.77 × 10⁻¹⁵ in density and
5.55 × 10⁻¹⁴ in thermal energy. The comparison covers four updates in
one zoom region. Galaxy formation and rotation curves require later
outputs. See the [per-step measurements](results/g434_resume280_1798507/comparison.json).
