# Gas growth and mesh refinement in the original G451 pair

The [spatial census](../g451_fine_region_1923024/) locates the gas on
levels above 12 at redshift 39. A difference in refined volume can
reflect a difference in how the models allocate cells. To compare
the gas itself, the [analysis](../../tools/g451_amr_mass.py) sums
the gas in identical comoving volumes in the two runs.

## Selection and controls

We take the union of level-12 cells that have children in either
model at redshift 39. Each spans 6.1035 comoving kpc/h. We compare
gas masses there at redshifts 48.982 and 39, using only volumes
completely covered at level 12 or finer in all four snapshots.
We sum over leaves and verify the volume in integer units of a
level-20 cell. Missing coverage has its own count. Empty selections
have no estimated mass change.

Each control uses the remaining unrefined sites on level 12 within
the same level-eight parent. If a parent has n selected and c control
sites with complete coverage, each control carries weight n/c. Parents
with no controls drop out of both sides of this comparison. The output
also reports all matched sites before this restriction. The calculation
divides the final mean gas mass by the initial mean and subtracts one.
The [three zones](../g451_region_history_1860287/) separate the 175
inner parent cells, the other 1,840 selected parents and the rest of
the box. Only parents containing refined sites enter the comparison.

## Interpreting the particle term

For every split ΛCDM site at redshift 39 we reconstruct the [gas
term and particle count](../g451_refine_1894185/). Gas contributes
in units of the initial gas mass per level-12 cell when its tracer
fraction exceeds one half. Each eligible CDM particle contributes
its cloud-in-cell weight. We count sites where the gas term reaches
eight, where adding the CDM term reaches eight, and where their sum
falls below eight. The diagnostic uses the saved fields. It cannot
recover the actual flags at an earlier refinement pass or account for
the mesh buffer. QUMOND has no CDM and has a separate rule for the
advected initial grid level.

Conditioning on the final mesh selects a particular environment.
The control matches the parent distribution but cannot remove this
selection or distinguish the effects of initial conditions, expansion
and gravity. The cells share a single zoom. Neither mass growth nor
refinement establishes rotational support.

## Execution

Grammar accepted [job 1923073](submit.psv). It can start once the
spatial census in job 1923024 succeeds. The [allocation](scheduler.txt)
requests two CPUs, 8 GiB and 15 minutes. The [script](../../tools/g451_amr_mass.sbatch)
checks both restart histories and the independent spatial totals.
It reads four existing snapshots and writes no snapshot or backup.
The integration and subsequent restarts do not depend on this analysis.

The [seven tests](tests.log) use synthetic data, including the four
small HDF5 inputs with step 53. They do not report simulation results.
The job was pending at registration. Before using the measured values
under /gpfs/kjhan/RAR_QUMOND/analysis/g451_amr_mass_1923073, check for
G451_AMR_MASS_VERIFIED in COMPLETE, no FAILED marker and valid
artifacts.sha256, inputs.sha256 and parents.sha256. Inspect matched.json
for the support and coverage of each comparison.
