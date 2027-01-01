# First sink capture in the G451 QUMOND calculation

The G451 QUMOND runtime enables composite sink sources and sequential
seeding. The [first native step](../g451_l13_subgrid_contract_1914693_1914869/)
contained zero black holes. The binary from job 1914869 contains the
guard in merge_sink that stops when the FoF grouping would reduce the
sink count. The case concerns numerical capture at the code's merger
radius. Having two black holes alone does not trigger the guard.

## Native probe

Grammar job 1920013 uses the same G451 QUMOND binary and the initial
gas fields from the [two-sink periodic control](../qumond_mpi_sink_pair_1763394/).
It compares the original separated sinks with a close pair of the same
masses and nonzero relative velocity. Each case has its own single-rank
step on one CPU with 2 GiB per task and no reachable dump.
The driver checks that the control finishes and that the close case
reaches the named merger guard after recording both live sinks.
The maximum time is eight minutes and the diagnostic allowance is 256 MiB.
The [effective inputs](output_policy.txt) and [source digests](parents.sha256)
identify the staged data. The [scheduler test](preflight.txt) gives an
estimate for the two parallel cases. The [live accounting](slurm.psv)
records the job and the superseded one-core registration. The probe was
pending at registration.

## Astra 6.3 design review

Astra recommends keeping the current FoF grouping and survivor
selection. The first sink update at a synchronized endpoint can apply
one capture transaction after the final gravity kick and stellar mass
return. The transaction needs a complete map of incoming and surviving
IDs, followed by reconstruction of the sink clouds and Bondi sampling.
Sequential seeding follows the capture and feedback stages.

Check the group mass, momentum and centre of mass in the periodic box.
The audit also needs the sums of stored fuel, feedback energy and all
pending AGN channels on either side of compaction. Record the loss of
relative kinetic energy separately from the AGN budget. Rebuild the
force from the synchronized gas and sink sources for the next step.
The first integration check of support for a capture should compare
continuous and restarted calculations on one and four ranks. It should
follow the remnant ID, both feedback budgets and the refreshed force
into the next common step.

## Accretion and capture at the endpoint

The first update samples the gas for Bondi accretion. The accretion
routine then multiplies the rate by the completed interval's level
time step. At fixed gas properties, the uncapped rate for a combined
black hole scales as \((m_1+m_2)^2\), whereas the sum for the two
original bodies scales as \(m_1^2+m_2^2\). The integration plan under
review applies the completed interval's accretion and AGN feedback
to the original bodies, then compacts any FoF groups and republishes
their gravity for the next interval. Fable and Opus 5 both ended
their read-only requests without a verdict on this ordering.

## Opt-in post-feedback capture

The experimental switch is `RAR_QUMOND_POST_FEEDBACK_CAPTURE=1`.
The first sink pass prepares the accretion clouds for the original
bodies. They accrete and inject AGN feedback for the completed time
step. A separate pass then applies the existing FoF capture rule
before any sequential seeding. The remnant receives the original
group's mass and momentum and the sums of stored fuel, coarse
accretion counters, and pending feedback. The code accounts for the
loss of relative kinetic energy as part of the numerical capture.
The ordinary stellar endpoint then publishes one new force for the
next interval. The change uses the fixed radiative efficiency of the
current G451 runs.

The HDF5 source mode records the option in bit 7. The reader decodes
this bit as a restart policy before passing the material source mode
to the native gravity and stellar routines. This preserves the exact
source-mode requirement of the primordial stellar source routine. A
synchronized checkpoint with the original merger guard can enable
capture when all other source settings agree. Subsequent restarts use
the recorded capture mode.
Both currently submitted G451 writers use the guarded executable.

The Fortran unit checks exercised the conservation routine from the
runtime. It accepted a conserved capture and an unchanged roster and
rejected changes to mass, momentum, or a pending AGN channel. The
[native MPI comparison](../../tools/g451_q_capture.sbatch) also checks
the survivor, source publication and restart of a small two-body
fixture.

The source-mode unit test compiled the actual primordial eligibility
function with both guarded and enabled policies. It passed for fresh
runs, a promotion from the guarded mode and a restart from a checkpoint
with capture enabled. The HDF5 checks accepted a periodic remnant and
rejected a reused sink ID and an incorrect centre.

Grammar job 1921307 uses the verified G451 QUMOND build in an isolated
directory. The updated HDF5 writer and reader compiled and linked with
the archived Intel MPI toolchain. The job replaces pending 1921147.
It tests a separated pair on four ranks and the same close pair on one
and four ranks. The four-rank case compares its uninterrupted and
restarted endpoints. An additional restart reads the verified mode-127
two-tracer checkpoint from 1781748, with 33 stars and two black holes.
It enables capture and checks the survivor, the budgets and the
mode-255 output after one step. This control uses a spatial capture
criterion to exercise the transaction in the existing fixture.

The allocation requests four CPUs, 16 GiB in total and 12 minutes.
It schedules three small HDF5 dumps near redshift 1.5 and one near
redshift 48.6, with a combined budget of 320 MiB and zero backups.
The effective decks are under
`/gpfs/kjhan/RAR_QUMOND/runs/g451_q_capture_rVEHzqPq`.
The [Slurm script](../../tools/g451_q_capture.sbatch) matches the
spooled copy in the same submission directory as the compile and
link log,
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_q_capture_submission_gPAN5aNo`.
The job awaited priority at registration.

## Radial captures with zero orbital angular momentum

The four archived ΛCDM controls, with one and eight ranks and two
tree orders, each logged a NaN remnant spin for a pair with zero
relative velocity and zero initial spins. The orbit fit divided
by the magnitude of a zero angular momentum vector. The correction
uses zero orbital spin contribution when the orbital axis is
undefined and stores a zero vector for a zero-spin remnant.
A floating-point trap test passed for a radial pair, a radial
pair with input spin, and a pair with an orbital axis.
[Archived controls](../g434_sink_merge_audit_1766890/README.md) and
[remnant spin code](../../../patch/lagRamses/sink_particle.kjhan.f90).

Grammar job 1920455 rebuilds the sink object in isolation and runs
the original and corrected executables on the same archived
initial state. Each uses one rank with 4 GiB. The job requests
15 minutes and an unreachable output at \(a=1.1\). It compares
the two capture ledgers, the surviving ID and mass in the
sink log, and the spin. The effective namelists are under
`/gpfs/kjhan/RAR_QUMOND/runs/g451_sink_spin_wTiXwETr`.
The submission manifest is under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_sink_spin_submission_5oUBMdhV`.
The job was pending at registration. [Regression script](../../tools/g451_sink_spin_regression.sbatch).

## Orbital axis in a periodic box

The spin fit uses the direction of the orbital angular momentum.
The position accumulator stores mass-weighted offsets from the group's
first member. The velocity accumulator stores mass-weighted velocities.
The code now divides each sum by the accumulated mass, takes the minimum
image of the separation from the group centroid, and crosses that
separation with the velocity relative to the group.

The extracted merger loop was compiled with GNU Fortran 11.5 in serial
and with two OpenMP threads, with bounds checks and traps for invalid
operations, division by zero and overflow. Two copies of each group
were tested. One copy was translated across a periodic face, given a
uniform velocity boost and rescaled in mass by 2⁻²⁰. The corrected
code recovered the analytic spin in both frames for an unequal-mass
pair in both input orders, a three-member group, and a radial pair.
The uncorrected code missed the analytic spin axis even for the
interior unequal-mass pair. These results cover the spin calculation
and group accumulation. Job 1920455 separately exercises the previous
zero-orbit fix in the archived executable.

## Checkpoint validation

The G451 continuation audit can now reconcile a missing black hole ID
with the [lagRamses capture ledger](../../../patch/lagRamses/SMBH_CAPTURE_LEDGER.md).
The ledger must describe the capture within the interval bounded by the
coarse steps saved in the two checkpoints. The audit checks the survivor,
the newly assigned IDs and the final list of live IDs. Each new continuation
that uses this audit records the digest of the ledger if one is present.

An offline replay used the original JSONL logs from the
[one-rank and eight-rank G434 controls](../g434_sink_merge_audit_1766890/).
The initial sink catalogue and the final sink log bracketed the
interval. Both replays recovered the capture of ID 2 by ID 1.
The earlier cloud audit measured a remnant code mass of
\(2.0000000000000004\times10^{-8}\) in both controls. The synthetic
HDF5 test verifies that the G451 auditor rejects an unexplained disappearance
and accepts the same checkpoint pair when the capture is documented.
G451's QUMOND merger guard still applies.
