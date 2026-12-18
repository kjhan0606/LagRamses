# Calibrated L14 birth selection and black hole scope

Grammar 1781562 uses the [isolated runner](tools/astra_peak_dual_reference.sbatch)
at a1231fa4 and the archived 19-field CPU build 1776473 at afa41619.
The input comparison uses 1781057, the static fields of 1781290, the
Lambda CDM inputs of 1781289 and the [1781526 mask audit](results/peak_reference_mask_1781526/README.md).
At first inspection the job ran on grammar001. The input hash and white noise checks passed, and rank 0 reported the slot 19 birth mask at level 14 with cut 0.5. This record covers startup only. Check the final status in
`/gpfs/kjhan/RAR_QUMOND/runs/astra_peak_dual_reference_1781562`.
The job requests 16 ranks with one thread and 20 GiB per rank. The single
synchronized step starts at z=99, with no snapshots or backups and an
8 GiB budget. The older executable lacks the 18-field flux diagnostics
of the parallel startup comparison. A pass establishes no accuracy bound
on local internal energy or a later galaxy population.

Both MUSIC logs give pnorm = 3.14114237836e-11 at h = 0.6736 and
ns = 0.965. The script verifies the committed MUSIC configurations,
runtime normalization, shared white noise at every level and IC hashes.
The transfer functions and backgrounds differ. The gas-only QUMOND
initial conditions use a phenomenological baryon-only transfer.
The [mask audit](results/peak_reference_mask_1781526/summary.json)
found 30,114,000 common L14 cells. Their fractions of cosmic gas mass
are 6.85213129e-6 in QUMOND and 7.07683750e-6 in Lambda CDM.
Multiplying the latter by Omega_b/Omega_m gives 1.10761940732e-6
in simulation units, consistent with the Lambda CDM inventory.
QUMOND has Omega_m = Omega_b. Equal initial masks need not enclose
equal gas masses or select the same material after mixing.

## What the common selection means

The target mass fraction must exceed 0.5 at level 14 or finer.
Lambda CDM uses slot 18 and allows level 15. The trial QUMOND grid
ends at level 14. Its slot 18 tracks level/128 for regridding while
slot 19 carries the binary target. In patch/lagRamses,
`star_formation.kjhan.f90` calls `rar_birth_allowed` on a primitive
fraction. In `sink_particle.kjhan.f90`, `kjhan_make_sink` instead
passes conserved target density and local gas density. The 18-field
QUMOND startup 1781290 did not impose this spatial selection.

A gas cell must also be a leaf. With stars enabled, both stellar and
gas densities must reach the threshold from n_star = 1 per cubic cm.
The Jeans criterion, quenching and exclusion around existing sinks
also apply. The seed mass is capped at 100,000 solar masses and by
available cell gas. The density threshold alone cannot predict when
multiple candidates will appear. The two models also differ in their
source ordering. Lambda CDM applies AGN feedback before creation in
`amr_step.jaehyun.f90`. The composite endpoint finishes the old
gravity kicks, processes stellar return, then creation, accretion,
feedback, cooling and stellar births. A common spatial gate leaves
these differences in place.

## Decision before extending the galaxy calculation

The first step can test the common fields and their transport. It cannot
justify a single black hole for a halo assembled from multiple progenitors.
A fresh first birth closes the QUMOND creation window even if another
site later becomes eligible. Simultaneous multiple survivors on one
level abort. In the 1776473 source, see `qumond_composite_runtime.f90`
lines 727–756 and `sink_particle.kjhan.f90` lines 105–119, 813 and
1525. The merger search independently rejects a change of count.
The configured capacity of eight gives no permission to bypass these
checks. [1763394](results/qumond_mpi_sink_pair_1763394/README.md) used
two separated preloaded bodies. [1766890](results/g434_sink_merge_audit_1766890/README.md)
exercised a prescribed merger with CDM. [1776598](results/peak_dual_restart_1776598/README.md)
checked one accreting body on restart.

Before interpreting stellar or AGN populations, implement a separate
opt-in transaction at the synchronized endpoint. Keep the current guards
for the original mode. Record physical IDs before creation, gather
owner-only candidates with deterministic periodic distance and tie
handling, and check capacity before any gas debit. Use permanent IDs
for the before-to-after merger map. Cloud particle indices are local
to a particular catalogue. Account for the gas, all elements, both
tracers, momentum, radiation, thermal and mechanical energy reservoirs,
and unresolved orbital kinetic energy. Close elapsed-interval accretion
and feedback on the old roster before admitting newborns to those
operations. A single prior count cannot express mixed ages. Reconcile
the cloud lists, replicated physical roster and force cache once at the
same epoch without duplicating kicks or depositing cloud mass twice.
Review the order against Lambda CDM before enabling the new branch.

The first decisive test should start empty, create one seed and then
a second while the first accretes, and compare per-ID records on one
and several MPI ranks. Require no retroactive newborn accretion or
heating and verify a restart with both IDs present. Then exercise a
merger near an ownership boundary and compare continuous and restarted
histories, including the survivor and pending AGN energy. Until these
pass, restrict the matched selection claim to input geometry and
observed transport. No changes to either live solver are implied here.
