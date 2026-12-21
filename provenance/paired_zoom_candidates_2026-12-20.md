# Calibrated zoom candidates and restart scope

## Keep the first zoom and prepare the second pair

The [fixed apertures](results/peak_reference_aperture_evolution_1790291/)
show gas accumulation at l_PP in both parents by z = 48.98. The
[radial profiles](results/peak_parent_shell_time_1790346/profiles.pdf)
show why we also selected q_PP for an initial-condition calculation.
The central excess above the first shell ranks at the 94th percentile
in QUMOND and the 98th in ΛCDM at q_PP. At l_PP the corresponding
percentiles are 62 and 99.5. The pilot time-step test preserves the
ordering. Neither location is an established galaxy progenitor.

Grammar 1790373 uses b5b6c611 and the lagMUSIC binary whose digest begins
841e891a916d. Its directory is
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_qpp_zoom_1790373`.
The 100 Mpc/h box starts at redshift 99. L8 comes from the shared white
noise of 1781020. The two models use the same six fine seeds, 20261154
through 20261159, at q_PP. The first two follow the earlier L10 pilot
1775420. Short waves differ from the distant l_PP patch by design.
The two branches use different density and velocity transfer functions.
The QUMOND seed is a baryon-only GR calculation on a Λ background.
The run makes GRAFIC files with a 32 GiB budget. It launches no RAMSES
evolution and writes no HDF5 snapshots or backups.

The [initial conditions](results/peak_qpp_zoom_1790373/) passed in
20 min 27 s. The translation (−116, −40, +46) moves the original cell
(244, 168, 81) to (128, 128, 127). All 8,650,752 initial CDM samples in
the inner region have room for interpolation with five cells to spare.
The number of particles bound to any future galaxy remains unknown.

Grammar 1790387 depends on successful completion of 1790373. It uses
708ff817 to stage the primordial chemistry, refinement tracer and common
target mask under
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_qpp_fields_1790387`.
The job links the density, velocity and displacement files in place. It
has a 6 GiB budget for extra fields and diagnostics. QUMOND uses separate
fields for the refinement level and target selection. The script checks
each target plane against the ΛCDM selection. The [fields](results/peak_qpp_fields_1790387/)
passed in 35 s. The two masks select the same 30,114,000 L14 cells.

## From the initial fields to the first step at q_PP

Grammar 1790451 (e6ccc2b6) reads the original and refined gas fields
after 1790373. It uses the same 33 parent cells as the first candidate,
with a nominal comoving radius of 0.78125 Mpc/h about each centre. It
subtracts the mass-weighted bulk velocity and compares the sum over
boundary faces with the volume integral of the discrete divergence.
A positive rate means net inflow in this frame. This is an instantaneous
diagnostic at z = 99. It cannot show that gas will stay bound.
The [measurements](results/peak_qpp_flux_1790451/) show inflow in
both models at both sites. In ΛCDM the specific angular momentum of
the gas at q_PP fell by 44% between the parent and the zoom. Most of
this difference already appears on L8. [Exchanging the fields](results/peak_qpp_moments_1790489/)
attributes −45.24 percentage points to the velocity change and +1.52
to the density change. The [fourth-order gradient and Laplacian](results/peak_qpp_operator_1790509/)
predict the change well at the same position in a distant zoom. At the
centre of the new patch the vector residual is still 43% of the change.
The direction also depends on the aperture. Use the cold gas and stars
of a formed galaxy to determine the disc axis.

The [replay at l_PP](results/peak_qpp_replay_1790423/) tested the
log readers. Grammar 1790426 (ΛCDM, eight MPI ranks) and 1790427
(QUMOND, sixteen ranks) depend on 1790387. Both use 4c9a4054 with
minmod reconstruction. They read L8–L14 fields and target the same
scale factor, 0.01000222816632185, after one step. The expansion
histories differ. Matching the scale factor does not match the cosmic age.
ΛCDM permits refinement to L15. QUMOND stops at L14 and uses comoving
cloud widths of two L14 cells. The QUMOND executable uses mode 127.
Compare the tagged mass with the integral of the appropriate input
density in each model. The ΛCDM mass unit includes CDM.

The runs use `/gpfs/kjhan/RAR_QUMOND/runs/` with subdirectories
`peak_qpp_first_l_1790426` and `peak_qpp_first_q_1790427`. Each job
checks the digest of `effective.nml` before launching. The files enable
cooling, UV heating, metals and stellar and AGN feedback. Dust and
radiation transport are off. Neither run should produce stars or black
holes this early. Both start from the initial fields with nstepmax = 1.
There is one dummy output epoch at a = 1.1, tout = 1e100, and both
periodic intervals are 10⁹. Each job rejects snapshots and backups.
The diagnostic budget is 8 GiB per job. About 159 TiB was free.
The [ΛCDM step](results/peak_qpp_first_l_1790426/) passed after
8 min 26 s. The reader counted 49,970,817 CDM particles across the box.
The [QUMOND step](results/peak_qpp_first_q_1790427/) passed in 19 min
38 s. Both logs give the same expansion factor. The QUMOND gravity
residual reached at most 9.95 × 10⁻¹⁰. This does not quantify the
error in the force near a refinement boundary.

## Compare the two fields at the same early epoch

The [q_PP QUMOND checkpoint](results/peak_qpp_early_q_1790529/)
passed after 55 min 4 s. It contains 47,607,589 leaf cells. The
step-8 scale factor matches l_PP to the logged precision. Grammar
started the ΛCDM, Newtonian control and restart jobs after this check.

The second pair uses the same early epoch as l_PP, a = 0.01007596192292711.
Both jobs start from z = 99 at q_PP. Revision 5a141a31 checks the first
steps and their measured epochs before running. It uses the same binaries
and physics as 1790426 and 1790427. The QUMOND step increases from 0.01
to 0.0425 in code time with the secant initial guess. ΛCDM limits the
fractional change of the scale factor to 0.0009. Its snapshot time must
match the actual QUMOND header. Both jobs reject solver failures,
negative internal energy alerts, additional dumps and backups.

| Grammar job | Required success | Intended output | Estimated size |
|---|---|---|---|
| 1790529 | 1790427, plus the verified ΛCDM step | QUMOND step 8 of 9 | 12–16 GiB |
| 1790530 | 1790529 | ΛCDM at the measured QUMOND epoch | 16–22 GiB |
| 1790536 | 1790530 | Paired field statistics | Small tables only |

The effective files were staged and checked before release. They
match the early l_PP settings byte for byte. Both use noutput = 1,
tout = 1e100 and fbackup = 1e9. At release 159 TiB was available.

* `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_early_q_1790529/effective.nml`
  uses aout = 1.1, foutput = 8 and a budget of 32 GiB.
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_early_l_1790530/effective.nml`
  uses match_aout, aout = 0.01007596192292711, foutput = 1e9 and
  a budget of 40 GiB.

Job 1790536 uses 1905ed02 and the [validated comparison](results/peak_calibrated_segment_compare_pilot_1782544/).
It compares acceleration and velocity differences over 1, 4 and 16
cells on L14, requiring coverage at every point along each segment in
both models. Separate cuts at depths of 1, 3 and 6 cells measure the
sensitivity to the edge of refinement. This comparison includes the
different transfer functions and expansion histories. It cannot isolate
the effect of gravity alone or establish a galactic RAR.

## Isolate the effect of changing the force law

The [first measurement](results/peak_paired_shells_1790573/) compares
the central gas density contrast with the contrast in a concentric shell
from R to 2R. Grammar 1790573 reproduced the earlier block statistics
at l_PP and measured the initial conditions at both registered centres.
The z coordinates differ by 64 L14 cells. Use each site's translation
for the GRAFIC and RAMSES data.

At l_PP the QUMOND excess at step eight exceeds that of the Newtonian
baryon control by 0.029–0.032% of their shared initial excess, over
24.4–195.3 comoving kpc/h. At the smallest radius both excesses decline.
The radii overlap and the simulations begin with very smooth gas.
The relative difference does not establish a measurable disc signal.
At q_PP the ΛCDM initial gas density inside the smallest radius lies
3.06% below the cosmic mean. The location selected at the parent scale
need not coincide with a future galaxy centre.

Grammar 1790597 (a4625593) waits for 1790529 and uses the same executable,
initial fields, time step, cooling and feedback. The effective file at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_early_n_1790597/effective.nml`
changes only use_mond to false. This Newtonian control has no CDM.
It writes one step-eight checkpoint of 12–16 GiB. The run uses
noutput = 1, aout = 1.1, tout = 1e100, foutput = 8, fbackup = 1e9
and nstepmax = 9. The budget is 32 GiB and 158 TiB was free at release.

The executable requires use_mond for sequential black hole seeding.
The Newtonian job therefore sets RAR_QUMOND_SEQUENTIAL_SEED to zero
(source mode 63). QUMOND uses mode 127. The comparison requires both
inventories to show no stars or sinks. Neither checkpoint can be used
as a restart for the other mode. At l_PP the two QUMOND modes agree
to 1.78 × 10⁻¹⁵ in cell contrast over the central 128³ cube. This check
does not establish agreement after a source forms.

Grammar 1790607 (f0a3446c) requires both 1790530 and 1790597 to succeed.
It checks all 70 baryon input files, the stellar tables, the executable
and the namelist difference before comparing the two sites. It
produces small tables only. The superseded jobs 1790578 and 1790593
were held and cancelled before execution because the first Newtonian
runner requested the incompatible sequential option.

## Restart with sequential black hole creation

The running l_PP chain from 1789254 uses source mode 63. Its ΛCDM
counterpart 1782492 waits for the measured step-160 scale factor.
The [existing dependencies](peak_segment_recovery_2026-12-19.md) remain
unchanged. Neither configuration has been repointed at the second site.

Grammar 1790266 tests a separate mode-127 checkpoint from 1782687 with
the reader from 1782859 (c457998a) using 16 ranks and one thread per rank.
The effective file is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_sequential_cloud_resume_1790266/effective.nml`.
Only the restart index, input format and periodic output interval change.
The single dummy epoch is a = 1.1, tout = 1e100, foutput = fbackup = 1e9.
No new dump is scheduled. The diagnostic budget is 2 GiB and 159 TiB
was free at submission. Both cloud widths are 0.0001220703125 of the
comoving box. The original rank logs, empty particle and sink counts,
checkpoint digest and literal width declarations must agree before the
legacy import. The writer and reader both use mode 127.

The namelist enables metal enrichment, cooling, heating, stellar feedback
and AGN feedback. It disables dust and radiation transport. This single
step tests the restore of a pre-stellar state, the clock, force RMS,
inventory and solver residuals. Read the final manifest and summary
before using the result. [The single step passed](results/peak_sequential_cloud_resume_1790266/)
on grammar004 in 21 min 27 s. The test does not verify feedback after actual
births, evolution to a disc, or an interchange of source modes.

## Numerical sensitivity and the second site

Grammar 1790617 compared [14 pilot snapshots](results/peak_shell_resolution_1790617/).
The [figure](results/peak_shell_plot_1790640/shells.pdf) shows that the
gas response to switching from Newtonian baryon gravity to QUMOND has
the same sign at both resolutions. Its amplitude changes with resolution.
At step 160 the L13/L14 ratios run from 3.446 at 24.4 comoving kpc/h to
0.893 at 195.3 comoving kpc/h. L14 also adds short waves. These data
cannot establish convergence or give an error bar for the calibrated
zoom. The Newtonian baryon control isolates the force law. It cannot
stand in for ΛCDM.

For q_PP, each row below depends on the success of the preceding
calculation and on the stated additional checks. Each simulation reads
`/gpfs/kjhan/RAR_QUMOND/runs/<directory>/effective.nml`. These are
submission records. The completion markers and digests must pass before
interpreting any output.

| Grammar job | Revision | Directory | Check |
|---|---|---|---|
| 1790621 | c8cdff95 | peak_qpp_resume_1790621 | After 1790529, read both source widths from the mode-127 checkpoint and compare step 9 with uninterrupted evolution. |
| 1790641 | 84b15e84 | peak_qpp_segment_1790641 | Restart from step 8 and check the new checkpoint at step 160. |
| 1790654 | f8207f2e | peak_qpp_lsegment_1790654 | Also require 1790530. Check the measured QUMOND epoch before evolving ΛCDM from its own initial state at z = 99. |
| 1790659 | 2b75be1a | peak_qpp_compare_1790659 (analysis) | Check the common epoch, site and input manifests. Measure acceleration and velocity differences across 1, 4 and 16 cells. |

All three simulations have noutput = 1, tout = 1e100 and fbackup = 1e9.
The QUMOND runs use aout = 1.1. The restart test sets foutput = 1e9
and writes no dump (2 GiB budget, 158 TiB free). The longer run sets
foutput = 160 and writes one new 12–16 GiB dump (32 GiB budget).
ΛCDM uses match_aout, aout = 0.011699877790578905 and foutput = 1e9
for one 16–22 GiB dump (40 GiB budget). Both longer runs had 157 TiB
free at staging. No backups are scheduled. The comparison writes small
files only under /gpfs/kjhan/RAR_QUMOND/analysis.

These runs enable stellar and AGN feedback, metals, cooling and heating.
Dust and radiation transport are off. The checks cover the gas before
stars form. A matched epoch at z ≈ 84.47 tests early evolution and
does not provide a galactic rotation curve.

## Separate the initial gas distribution from subsequent evolution

The old step-160 control 1778799 uses the pilot normalization. It cannot
isolate the force response of the calibrated runs. Grammar 1790673
(l_PP) and 1790674 (q_PP) use ecb87548 to evolve Newtonian baryons
from z = 99. Both use the local QUMOND initial conditions and background.
They check the executable, 70 input files and stellar tables against
the corresponding early pair. They repeat the first nine steps of the
Newtonian runs 1782256 and 1790597 and check their gas mass and force
RMS. Job 1790674 waits for 1790597. The composite solver disables the
phantom density and sequential seeding in the control. Any birth invalidates
this interpretation. The QUMOND segment restarts at step 8 whereas
the Newtonian control evolves continuously. Restart agreement to the
next step does not bound accumulated numerical differences.

The two files checked at staging are
`/gpfs/kjhan/RAR_QUMOND/runs/peak_n160_1790673/effective.nml` and
`/gpfs/kjhan/RAR_QUMOND/runs/peak_n160_1790674/effective.nml`.
Each job uses 16 ranks and 20 GiB per rank with a 22-hour limit.
Both change only nstepmax to 161 and foutput to 160 from the respective
Newtonian early runs. Each has noutput = 1, aout = 1.1, tout = 1e100
and fbackup = 1e9. Each writes one 12–16 GiB checkpoint without a
backup. The total estimate is 24–32 GiB with 157 TiB free at staging.
Each job checks for 32 GiB free before launch.

For a gas density contrast field or a linear measurement of it, write
Q for QUMOND, N for the matched Newtonian control and L for ΛCDM.
The subscript 0 denotes the initial state, with N₀ = Q₀. Then

```
Q − L = (Q₀ − L₀) + [(N − Q₀) − (L − L₀)] + (Q − N).
```

Only Q − N measures the response to the gravity switch on the adopted
baryon-only background. The middle term includes the different initial
velocities, CDM, expansion histories and hydrodynamic responses. It
cannot identify any one of these effects. The code forms Q − N directly
before projecting the spatial fields to avoid subtracting two much
larger differences. It also measures all terms in the same inner sphere
and neighbouring shell at four radii.

The spatial calculation averages the central 128³ cells to 32³, 16³
or 8³ blocks. It removes either the mean or the mean and a linear
gradient. For each term T the signed projection onto D = Q − L is
⟨T,D⟩/⟨D,D⟩. These coefficients sum to one but can have either sign.
They are not probabilities or fractions of independent variance. The
ratio rms(Q − N)/rms(Q − Q₀) instead uses the change within QUMOND
as its reference. The three block sizes probe the same volume.

Grammar [1790688](results/peak_contrast_terms_1790688/) and
[1790689](results/peak_contrast_terms_1790689/) passed the spatial
identity and reproduced the archived radial measurements in 52 and
64 seconds, respectively. At l_PP the step-8 calibrated initial
projection ranges from 0.9892 to 0.9905. The step-160 pilot used
different amplitudes. Comparing these two outputs directly would
confound elapsed time with the initial normalization.

The remaining analyses use 2c093595 and read the snapshots without
writing new ones. Slurm requires all listed predecessors to succeed.

| Job | Position | Epoch | Predecessors |
|---|---|---|---|
| 1790703 | q_PP | step 8 | 1790607 |
| 1790704 | l_PP | step 160 | 1782492 and 1790673 |
| 1790705 | q_PP | step 160 | 1790654 and 1790674 |

## Compare the same fields over time

In [the pilot with matched normalization](results/peak_gap_history_1790715/),
the ratio of QUMOND to ΛCDM gas fluctuations increases between
steps 8 and 160. The RMS difference of their spatial distributions
also increases. Removing the linear gradient makes the sign of
the small gravity contribution sensitive to the mesh. The earlier
pilot and calibrated fields must remain separate.

Grammar 1790720 (l_PP) waits for 1790704. Grammar 1790721 (q_PP)
waits for 1790703 and 1790705. Both use 823d7926 with one CPU,
6 GiB and a 20-minute limit. Each reads six snapshots and writes
compact tables only. The jobs check the executable and the initial
fields between epochs, verify the QUMOND restart source, and use
each site's recorded centre. They compare the new spatial results
with the previous single-epoch measurements. These jobs have no
second calibrated resolution or half-step counterpart.

## Evolve both sites to a third common epoch

The target scale factor is 0.01387312356273937 (z = 71.082). The
[uniform baryon calculation](results/peak_runtime_projection_1782480/steps.tsv)
reached this value after 320 intervals at a fixed code step of 0.0425.
The log numbers its completed intervals from zero. The end of interval
319 corresponds to the checkpoint with nstep_coarse = 320. A smaller
step on the refined mesh could change the actual epoch. The q_PP
comparison must then stop for review before ΛCDM is launched.
The [clock replay](results/peak_clock_replay_1790754/) reproduced
all 153 logged scale factors from the existing L14 pilot interval.

| Site | QUMOND | ΛCDM | Acceleration and velocity comparison |
|---|---:|---:|---:|
| l_PP | 1789313 | 1789434 | 1789437 |
| q_PP | 1790730 | 1790736 | 1790745 |

The first row follows the [earlier restart](peak_segment_recovery_2026-12-19.md).
The q_PP row is conditional on successful completion of its earlier
segments. No job in this table establishes a result until its own
checks pass.

* Grammar 1790730 (bef4d6ce) waits for 1790641. It reads the native
  mode-127 step-160 checkpoint. Both source widths must equal two
  comoving L14 cells in both files. The first interval after restart
  repeats the last interval of the previous run. The script checks
  both clocks, force RMS, inventory, cooling coverage and solver
  residuals. The run requests 16 MPI ranks, 20 GiB per rank and
  30 hours. Its effective file is
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_segment_1790730/effective.nml`.
  Only nrestart = 2, nstepmax = 321 and foutput = 320 change from the
  previous run. With noutput = 1, aout = 1.1, tout = 1e100 and
  fbackup = 1e9 the single new dump is 12–16 GiB (32 GiB budget).
* Grammar 1790736 (0c7280be) waits for 1790730 and 1790654. It checks
  both measured QUMOND epochs before starting from the same ΛCDM
  initial fields at z = 99. It requests eight MPI ranks, 32 GiB per
  rank and 22 hours. The file
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_lsegment_1790736/effective.nml`
  sets noutput = 1, aout = 0.01387312356273937, match_aout = true,
  tout = 1e100 and foutput = fbackup = 1e9. The single new dump is
  16–22 GiB (40 GiB budget). The ΛCDM step count can differ.
* Grammar 1790745 (64c1dba0) waits for 1790736. It checks the common
  site and epoch before comparing velocity and acceleration increments
  across 1, 4 and 16 cells on L14. It requests one CPU, 32 GiB and
  45 minutes and writes compact diagnostics.

The two simulations had 157 TiB free at staging. Their combined estimate
is 28–38 GiB with no new backups. Cooling, heating, metal enrichment,
stellar and AGN feedback remain enabled. Dust and radiation transport
are off. Both jobs test evolution before stellar and black hole births.
They cannot establish a mass or force resolution for a formed galaxy.

## Compare with the parent calculation near redshift 49

In the [uniform run](results/peak_clock_replay_1790754/), the expansion
factor first exceeded 0.02 at step 621. We use that exact value,
0.02000715729523397, as the next common epoch. These submissions
require their predecessors to finish successfully.

| Position | QUMOND | Previous QUMOND | ΛCDM | Previous ΛCDM | Common fields |
|---|---|---|---|---|---|
| l_PP | 1790789 | 1789313 | 1790795 | 1789434 | 1790799 |
| q_PP | 1790790 | 1790730 | 1790796 | 1790736 | 1790800 |

QUMOND jobs (a2d109f8) use 16 ranks and 20 GiB per rank. They read
checkpoint 3 at step 320 and write checkpoint 4 at step 621. The first
site uses the mode-63 executable and the second uses mode 127. Each
job checks the overlap with the preceding interval and checks the
clock at steps 480, 619, 620 and 621. No output is scheduled for 480.
At the pilot median of 265 seconds per interval, 302 intervals require
about 22 hours plus startup and I/O. The 40-hour limit provides room
for slower steps. Any departure from the reference clock or any
stellar or black hole birth requires review before using these fields.

The ΛCDM jobs (46f93b2f) require both the corresponding QUMOND run
and the earlier ΛCDM result. They verify the measured scale factors
and start from their own calibrated initial fields at z = 99. They
use eight ranks, 32 GiB per rank and a 40-hour limit. The ΛCDM
calculation can reach the required scale factor in fewer steps.
The two analyses (19b6fb03) read each pair with one CPU, 32 GiB and
a 45-minute limit. Each checks the centre and computes increments
of the velocity and gravitational acceleration on common L14 cells.

The four effective namelists checked before release were

* `/gpfs/kjhan/RAR_QUMOND/runs/peak_zoom_q49_1790789/effective.nml`
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_zoom_q49_1790790/effective.nml`
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_zoom_l49_1790795/effective.nml`
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_zoom_l49_1790796/effective.nml`

All four use noutput = 1, tout = 1e100 and fbackup = 1e9. The
QUMOND runs set aout = 1.1, foutput = 621 and nstepmax = 622.
Each writes one 12–16 GiB output. The ΛCDM runs set match_aout,
aout = 0.02000715729523397, foutput = 1e9 and nstepmax = 621. Each
writes one 16–22 GiB output. The combined estimate is 56–76 GiB
with no backups and 156 TiB free at staging. Each job checks for
32 GiB free for QUMOND or 40 GiB for ΛCDM. Both branches use
cooling, heating, metals, stellar and AGN feedback. Dust and
radiation transport remain disabled. Comparing these early fields
does not establish the existence of matched galaxies.

## Check the mass resolution in the same volume

At l_PP the [common sphere](results/peak_common_volume_1790840/)
contains 1,103,277 fine CDM particles at z = 98.25. Its comoving
radius of 378.632 kpc/h is fixed by the volume of one million L14
cells. The nearest heavier particle and the nearest coarser leaf
in either model are outside the sphere. This establishes that the
initial region can sample that many particles. The number bound
to any eventual galaxy remains unknown.

The mean gas overdensities in that sphere are 0.06730 in ΛCDM and
0.000738 in QUMOND. These contrasts use the cosmic mean. The
[shell measurements](results/peak_paired_shells_1790573/) subtract
the local surroundings and therefore remove a spatially uniform
overdensity. The [radial velocities](results/peak_radial_velocity_1790829/)
also subtract the local bulk flow. Neither measurement identifies a
rotating disc. Grammar 1790843 applies the common sphere to q_PP
at the same epoch. Jobs 1790844 and 1790845 await the matched
snapshots near z = 49 at l_PP and q_PP, respectively.

## Two early zooms at the same scale factor

The [second ΛCDM checkpoint](results/peak_qpp_early_l_1790530/) and
[baryon control](results/peak_qpp_early_n_1790597/) passed. The
[restart check](results/peak_qpp_resume_1790621/) tested one QUMOND
interval. The following results refer to z = 98.25 and the common
378.632 comoving kpc/h sphere. The percentages in the final column
use the change in the Newtonian gas mass as the denominator.

| Site | Fine CDM count | Initial / final ΛCDM minus QUMOND gas mass gap | Extra QUMOND gain over Newtonian gas |
|---|---:|---:|---:|
| [l_PP](results/peak_mass_history_1790883/) | 1,103,277 | 98.9% | 4.4% |
| [q_PP](results/peak_mass_history_1790887/) | 1,061,959 | 98.6% | 6.9% |

The initial gas distribution dominates the early differences.
[Both apertures](results/peak_common_volume_1790843/) contain more than
a million fine CDM particles in ΛCDM. These are counts in fixed
volumes before galaxy formation. The [radial velocities](results/peak_radial_velocity_1790832/)
show mean outward motion in the innermost ΛCDM shell at q_PP even
though gas accumulates inside the larger aperture. The central
gas contrast there remains below that of the [neighbouring shell](results/peak_paired_shells_1790607/).
The [early force increments](results/peak_qpp_compare_1790536/) vary
with the distance cut from the refinement boundary.

The [replacement analysis](results/peak_contrast_terms_1790892/)
supersedes 1790703. Job 1790895 replaces 1790721 and waits for
1790705. The two step-160 mass analyses are 1790888 and 1790889.

## Newtonian baryon controls at step 320

Each row records Grammar submissions at a target expansion factor of
0.01387312356273937 (z ≈ 71.08). The two short tests start at step 8.

| Site | Restart test | Newtonian 160 to 321 | QUMOND | ΛCDM | Aperture mass | Density contrast |
|---|---:|---:|---:|---:|---:|---:|
| l_PP | 1791908 | 1791919 | 1789313 | 1789434 | 1791924 | 1791925 |
| q_PP | 1791909 | 1791920 | 1790730 | 1790736 | 1791926 | 1791927 |

Both short restart tests passed. The largest relative differences in
volume RMS acceleration were 5.73 × 10⁻¹⁴ at [l_PP](results/peak_n_restart_1791908/)
and 1.84 × 10⁻¹³ at [q_PP](results/peak_n_restart_1791909/). These
figures cover loading and one overlapping interval. The step-320
measurements are pending.

Revision 08ac4276 uses the binaries from 1782256 and 1790597. Both
controls require mode 63, gravity with MOND disabled, zero iterations
for the second Poisson solve and no births. Revision 5e83fe1b requires
the short restart check and the step-160 run (1790673 or 1790674) to
pass. The first interval overlaps the parent trajectory. One interval
beyond the new output permits a subsequent overlap check.

Both runs at each site request 16 ranks and 20 GiB per rank. The
short check has a 50-minute limit and the extension has 20 hours.
All four files have noutput = 1, aout = 1.1, tout = 1e100 and
fbackup = 1e9. The short tests use foutput = 1e9 and write no
new dump. Each extension sets foutput = 320 and requests one 12–16
GiB checkpoint. We expected 24–32 GiB in total with no backups
and measured 136 TiB free at staging.

* `/gpfs/kjhan/RAR_QUMOND/runs/peak_n_restart_HoZPNxBn/effective.nml`
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_n_restart_9iOneJPp/effective.nml`
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_n320_12Wx2VMm/effective.nml`
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_n320_Hw7fIEZA/effective.nml`

The analyses use 1d50c080. They wait for all three simulations and
check the measured expansion factors in output 3 (QUMOND), 2
(Newtonian gas) and 1 (ΛCDM). Both analyses compare all 70 input
fields in QUMOND and Newtonian gas. The aperture has the volume of
one million L14 cells. Only the direct QUMOND minus Newtonian term
isolates the force switch on the adopted baryon-only background.
The total gap with ΛCDM also depends on the initial perturbations,
CDM and expansion. This test precedes the formation of a rotating disc.

## Testing a common mesh limit at q_PP

Grammar 1791224 (QUMOND, 16 ranks) and 1791225 (ΛCDM, eight ranks)
start afresh from the registered q_PP fields with the same scale
factor target as the previous first steps. Revision 5f137e8a sets
the maximum level to 22. Both use L8 through L14 initial data.
QUMOND assigns stars and sinks a width of two L22 cells. The
ΛCDM executable uses wide Morton keys. No dump or backup is
scheduled. These runs do not replace the L14 restart chains.

The [timing and birth criteria](results/peak_qpp_cost_1791268/)
rule out copying these settings into a long calculation. Under
ordinary cooling refinement the common L22 minimum for star and
sink formation would delay both to z <= 0.26. The first step only
tests the initial mesh, mass inventories, field and clock.

Both initial steps reached a = 0.01000222816632185. The
[ΛCDM check](results/peak_qpp_deep_l_1791225/) and the
[QUMOND reanalysis](results/peak_qpp_deep_audit_1791343/) reproduce
the lower ceiling results at the same site. The first QUMOND analysis
incorrectly expected only seven cooling records. The eight extra
records for empty levels have unchanged inventories.

## Forming stars above the initial mesh

The [small box](results/peak_birth_release_1791341/) isolates the
cooling restriction with a minimum birth level two levels above the
initial mesh. Changing only nlevel_collapse from zero to one led to
372 stellar particles instead of zero. The two runs share their
initial conditions, force, gas parameters and eight output times
in the diagnostic log. No snapshot or backup was requested.

The velocity slope, Riemann solver and time step matter. At a step
of 0.05 the [HLLC](results/peak_birth_release_1791325/) and
[LLF](results/peak_birth_release_1791330/) runs with minmod slopes
failed in the control at L6. The [sound speed limit](results/peak_birth_release_1791334/)
allowed that control to finish, but failed with stars on L7. The
successful eight shorter steps stop earlier than that failure.

With the [q_PP star formation thresholds](results/peak_birth_release_1791347/),
both small boxes reached the end of the intended interval in 40
steps of 0.01. The L7 case made 57 stellar particles, while the L6
control made none. Neither formed a black hole. These are synthetic
gas concentrations and an early test of the code.

The [longer interval](results/peak_birth_release_1791350/) at the same
star formation thresholds failed on L7 at index 4. Eight cells had
negative internal energy. The [time resolution experiment](results/peak_birth_fields_1791367/)
completed the 0.4 span with intervals of 0.01, 0.005 and 0.0025 on
both meshes. The control showed smaller changes in the acceleration
field as the step decreased. The runs with stars did not show the
same trend. They produced 57, 59 and 69 star particles. These tests
do not justify a global time step change in the active early zooms.

The [spatial comparison](results/peak_birth_map_1791373/) attributes
over 99 per cent of the squared acceleration difference in each pair
to regions that changed between L5 and L6 and their immediate face
neighbours. The global rms amplitude can conceal this effect. For
later rotation curves, compare force vectors and local AMR coverage
in each ring before interpreting the dependence on gravity.

The [common-grid solves](results/peak_birth_uniform_1791389/) reduce
the full-box change between 80 and 160 steps from 1.412% to 0.026%
at 128³. The difference in how the two adaptive meshes average the
field accounts for 75.5% of the signed projection along the observed
vector difference. The native field and the common solution averaged
over the same leaves still differ by about 4.1% at each endpoint.
These numbers apply only to the synthetic gas test.

For a paired zoom, both c457998a and e50c782e read nlevel_collapse
in AMR_PARAMS and apply the same cooling restriction in
flag_utils.kjhan.f90. With L14 initial data and L22 as the maximum,
exempting parents up to L21 requires nlevel_collapse = 7. The effect
would be global. Measure how much refinement occurs outside the
marked material before using this choice in a long calculation.
The CDM particle criterion can produce a different mesh from the
gas mass criterion. A common maximum does not ensure equal spatial
resolution. Preserve the current restart chains and measure forces
at common physical radii on independently evolved meshes.

## Peculiar accelerations on common L14 cells

At z = 98.25, the [first](results/peak_zoom_dirichlet_1791405/) and
[second](results/peak_zoom_dirichlet_1791406/) sites have QUMOND
inward fluxes per unit area 8.64 and 12.94 times the Newtonian
prediction from their own gas at 1.458 proper kpc. The ΛCDM gas
prediction at that radius is about 70 and 36 times the corresponding
QUMOND gas prediction. These points cannot test gravity at fixed
baryonic acceleration. The closed-surface flux and the centred vector
field address different questions. A harmonic tide changes the latter
while contributing zero net flux.

Across the two sites the native gradients match the saved potentials
to within 1.6e−11 relative to the centred field on the interior of
the 128³ cube. This requires fourth order for ΛCDM and second order
for the baryon runs. Repeat the split at the next matched epoch with
1791411 and 1791412. Both read existing outputs after the corresponding
gas contrast job succeeds.

## The surrounding gas changes the monopole at fixed local density

In the [calibrated parents at z = 48.982](results/peak_parent_exchange_1791420/)
we solved for the field of each gas map with QUMOND and compared
it with Newtonian gravity including the same CDM particles. Four of
24 combinations of site and radius changed their ordering when we
used the other gas map at all three smoothing widths. This selection
was exploratory. The failure of the first QUMOND parent blocked
1791427. [Job 1795177](peak_z9_recovery_2026-12-20.md) now awaits
the new pair near z = 9.

The [exterior exchange](results/peak_parent_exterior_1791436/) held
the gas fixed inside 324 or 510 proper kpc at q_PP. At 46.32 proper
kpc the Newtonian gas monopole stayed fixed. For a smoothing width
of 1.5 cells the QUMOND monopole decreased by 52.5% or 36.6% when
we replaced the exterior of the QUMOND gas distribution. Its
difference from gas plus CDM changed sign. At a width of two cells
it decreased without changing the ordering. This experiment covers
two selected regions of one early box. For a future disc we need to
check how the inferred radial force depends on the matter outside
the measured region, even when the inner density is well resolved.

## Choosing a minimum birth level and a stellar source width

The [four QUMOND runs](results/peak_birth_floor_1791459/) isolate
the minimum birth level from the cooling restriction. With L6 as
the minimum, the two meshes form 66 and 69 stellar particles.
Their central acceleration fields still differ by 17.1% of the
norm on the finer mesh. With L7 occupied the minimum level does
not change the result. No black hole forms. The [stellar density
check](results/peak_stellar_octets_1791481/) finds a maximum of
0.05554 equivalent H nuclei per cm³ at the endpoint, below 0.1.
This synthetic box does not test AGN feedback in a formed galaxy.

For the 100 Mpc/h box with L14 initial data and a cap of L22,
the [ordinary cooling restriction](results/peak_qpp_cost_1791391/eligibility.csv)
permits L19 from a = 0.09921, L20 from 0.19843 and L21 from
0.39685. The cap itself first becomes available at a = 0.79370.
These are earliest permitted epochs. The mesh also needs a local
refinement flag. Both executables accept a minimum level below the
cap. They do not necessarily flag the same cells, since the ΛCDM
calculation also uses particles.

A fixed comoving cloud one L19 cell wide spans 283 pc today.
The [NGC 2403 calculation](results/peak_disc_cloud_1791475/) shows
that this choice decreases the three-ring acceleration contrast
between QUMOND and baryons plus NFW by 15–21% at 62.5 pc spacing.
The change is about 1–2% for a 71 pc cloud. Test earlier refinement
of the marked region with compact sources before adopting a wide
cloud for an entire run. Count the support outside the marker,
including cells needed to resolve moving particles. A lower birth
threshold alone does not ensure a resolved source. The two early
zoom restart chains are unchanged.

## Early refinement of gas in the target region

The new option `rar_early_gas_refine` in REFINE_PARAMS defaults to false.
During the cooling restriction it permits an extra refinement request
only below the birth level. A parent must exceed the target mass
fraction cut and meet the gas mass threshold. The test uses the effective
mass factor after any adjustment for proper resolution. It never applies
during initialization. The ordinary mesh buffers and nesting rules still
apply. The option requires an adaptive birth mask and excludes a global
release or a separate spatial cut. It leaves the birth and feedback
prescriptions unchanged.

Both q_PP input decks specify a factor of eight at the affected levels.
In init_cosmo, the initial gas mass in code units equals the baryon
fraction times 8 to the power minus the finest initial level. Converting
to solar masses cancels the factor of total matter density. Thus, at
fixed Hubble constant, box size, baryon density and initial resolution,
the nominal threshold in both models is about 36,950 solar masses.
At z = 9 an L21 parent still needs roughly 3230 hydrogen nuclei per
cubic centimetre to meet it. The new option removes a time restriction
for these cells. It cannot guarantee an early star.

The [compiled flag test](results/peak_early_gas_1791570/) selected the
same three new cells in the two layouts. The [short QUMOND calculation](results/peak_birth_release_1791564/)
formed 69 star particles and no black holes. All 512 final L7 leaves
were inside the target. Of the 1520 L6 leaves, 1068 were outside it.
The result reproduces the globally released case on this small fixture.
No difference in cost or in the expected number of stars in a galaxy
can be inferred from this agreement.

An HDF5 checkpoint made with this option records the level and fraction.
A continuation must match both and may not switch the option on or off.
Older checkpoints without these fields use the default. In particular,
the existing l_PP and q_PP chains do not acquire early gas refinement.
Test the option in a fresh paired calculation before adopting it.

For an adaptive ΛCDM restart the code now recovers the initial level
from the contiguous GRAFIC list, checked against the stored initial gas
mass and the saved mesh limit. A restart skips init_cosmo. The level
matters because the cooling restriction starts above the original
particle mesh. The highest occupied level can change during evolution.
QUMOND already reads its original particle level from the checkpoint.
The [restart tests](results/peak_adaptive_restart_1791577/) exercise
the level calculation and input checks. A live ΛCDM continuation
with the new reader is still needed.

At [31.25 pc spacing](results/peak_disc_cloud_1791484/) a 70.79 pc
source reduces the QUMOND minus NFW contrast by 1.39% and 2.07%
for stellar M/L of 0.5 and 0.7. A 283.16 pc source reduces it by
16.40% and 23.17%. Prefer the compact source for the next pilot.
The change in the zero-width contrast between 62.5 and 31.25 pc
exceeds the effect of the compact source at 31.25 pc. Check the
force on the actual adaptive mesh before interpreting this contrast.

## Match the stellar prescription before evolving a galaxy

At the first matched epoch, the two [q_PP source records](results/peak_qpp_identity_1791627/)
agree up to entry 5,458,255. Only ΛCDM stores the additional 1,593
values for Population III. Neither run had formed a star. The stored
prescriptions would differ for a star born with zero metallicity.
Keep the existing early trajectories for their stated purpose. Start
a new pair from the initial conditions for the comparison with live
stellar populations. The [paired builds](results/peak_qpp_pop_1791622/)
use the same Population III data as the ΛCDM checkpoint.

The restart experiment uses the q_PP ΛCDM state at step 9 from
[1790530](results/peak_qpp_early_l_1790530/). Job 1791611 stopped at
the stellar identity check after restoring the correct initial level.
Job 1791636 uses the matching build. Both paths share the step at
a = 0.010080. One continues through a = 0.010084. The other reads
the intermediate HDF5 state before advancing to the same endpoint.
Thus this test measures the effect of a second restart. Both paths
have already read the original checkpoint. Eight MPI ranks use the
saved Hilbert domains. The initial mesh extends through L14 with a
cap of L15. The experiment tests the original adaptive mask and
cannot establish the accuracy of the L22 calculation.

Job 1791639 measures changes in the stored acceleration and gas
velocity. It uses common tagged L14 coordinates at all three outputs
and requires every cell along a segment to meet the same depth cut.
Subtracting the two final fields directly avoids cancellation between
two nearly equal squared norms. The change from the midpoint to the
continuous endpoint gives a second scale for comparison. These
outputs precede the next Poisson solve. The particle comparison
matches IDs and wraps displacements across the periodic boundaries.

The separate QUMOND calculation 1791645 uses the dense gas box at
z = 49 with early gas refinement enabled. It compares 160 intervals
of 0.0025 with a restart after 80 intervals. It uses the 19-field
build and tests the full stored stellar model against the digest
in the original ΛCDM zoom. The dense box and the ΛCDM zoom do not
share initial conditions and cannot be compared as a pair of galaxies.

The [four-rank calculation](results/peak_pop_restart_1791645/)
reproduced the mesh and all 69 stellar IDs after restarting.
[Every star formed from enriched gas](results/peak_source_history_1791652/).
In a [fresh one-rank box](results/peak_pop_fresh_1791671/) all 69
stars formed at zero metallicity. Over 5,255 primordial source
intervals the maximum stellar age reached 2.3191 Myr. No mass or
energy returned to the gas. A longer fresh calculation must first
measure a positive return. The current composite QUMOND path still
excludes primordial returns after restart or with multiple ranks.

The [ΛCDM zoom](results/peak_qpp_restart_1791636/) reached the
requested endpoint on both paths. The extra restart skipped one
update of the [energy integral](results/peak_source_history_1791653/).
This discrepancy prevents use of that integral to test conservation
across the restart.

The [two endpoints](results/peak_l_restart_compare_1791639/) agree
in CDM mass and mesh level for every matched particle. For tagged
L14 gas at a depth of at least six cells, the rms acceleration
difference is 2.50e-6 of the field rms and 0.636 per cent of its
change over one step. For the difference in acceleration between
adjacent cells those ratios are 1.64e-5 and 0.118 per cent.
For a separation of 16 cells the latter reaches 1.03 per cent.
These estimates apply only to the extra restart at step 10.

## Restoring the missing interval

The normal cosmological HDF5 reader now marks the mass and energy
totals as pending after a positive coarse step. The first time
update consumes that flag. The previous-step counter continues to
suppress repeated outputs and sink events. Synchronized QUMOND uses
its stored previous step. Both [CPU builds](results/peak_energy_build_1791684/)
passed the [fine-step test](results/peak_restart_clock_1791705/).

Using the same step 10 file and restarting once with the
[repaired binary](results/peak_qpp_restart_1791696/) recovered the
missing trapezoid. The residual relative to the continuous increment
is 1.095e-12. This change cannot repair earlier gaps in a stored
integral. The [four-rank QUMOND test](results/peak_pop_restart_1791699/)
also reproduced the saved clock and the stellar population with
enriched gas.

The [comparison between builds](results/peak_energy_state_1791717/)
found no changes in any of the 18 gas variables, the gravitational
potential or acceleration on the 14 occupied levels. All 49,970,817
CDM particles matched in periodic position, velocity, level and mass.
Both paths here restarted at step 10. The earlier comparison against
an uninterrupted step still measures a small effect of restarting.

## First returns from pristine stars

The [182-step box](results/peak_pop_fresh_1791697/) stopped before
the first expected ejecta. With the same seed, the [200-step box](results/peak_pop_fresh_1791712/)
sampled the onset at 2.721–2.736 Myr. This interval brackets the
2.731 Myr lifetime at the adopted upper mass limit. Eight stellar
particle slots contributed 80 positive returns. The gas received the
recorded mass and heat. This is a fresh serial calculation. Before
launching a paired zoom through star formation, verify distributed
primordial returns, checkpoint continuity and the first subsequent
births from gas with a small positive metal fraction.

## Experimental MPI continuation with pristine stars

The [review](results/peak_primordial_fable_20261220/) recommended
restarting while stars were returning mass. The [experimental build](results/peak_qmpi_build_1791726/)
requires an explicit compile option and a matching stellar source
record. The [two incompatible readers](results/peak_qmpi_negative_1791742/)
rejected the other build’s checkpoint before time integration.
The new branch is restricted to the synchronized QUMOND setup.
The ordinary production guards remain in force.

The [four-rank run](results/peak_qmpi_1791735/) saved a checkpoint
after 192 steps. Of the 83 stellar particles at that time, six
continued to return mass and two began returning mass in the
following eight steps. The [comparison by ID](results/peak_qmpi_check_1791736/)
verified exact continuity of the stored ages, including the first
interval after restart. All positive returns took place on one rank.
The code migrates particles to the owned leaf lists before evaluating
stellar sources. Processing positive returns on several ranks and
transferring a positive increment to a remote owner are separate
tests. The latter requires direct evidence from the receiver log
and the global inventory after communication.

## First stars with trace metals on the centered mesh

Moving the peak to the central domain boundaries produced positive
returns on ranks 1 and 4. The [strict run](results/peak_qmpi_partial_1791765/)
stopped after ID 94 formed with Z = 1.56e-19. The [sensitivity test](results/peak_qmpi_lowz_fable_20261220/)
used Z = 1e-11 only when looking up enriched yields below the table.
The gas and stars kept their actual abundances. A restart initially
checked a flag before reading it. The [corrected reader](results/peak_qmpi_build_1791780/)
resumed from step 197 and [rejected both changes of policy](results/peak_qmpi_policy_1791786/).

The [comparison at step 200](results/peak_qmpi_check_1791789/) found
the same stellar ages and masses. The first enriched returns failed
the H and He checks. The first resumed step also exceeded the x
momentum error limit by 2.66 per cent. Separate the precision of
small increments from the physical assignment of untracked ejecta
to the total metal field before using enriched histories in a zoom.
The origin of the first trace abundance remains unresolved. The
test produced no black holes and does not test AGN feedback.

## Distinguishing roundoff from an uncertain stellar yield

The [instrumented calculation](results/peak_qmpi_1791797/) reproduced
the original comparison and the two failed tests. With independent
[high precision sums](results/peak_qmpi_check_1791798/), the discrepancy
in the change of x momentum at step 197 fell to 7.33e-40 in code units.
The H and He changes followed binary64 rounding of the measured gas
increments. The original criteria remain in the diagnostic record.

The [common yield table](results/peak_wind_inventory_1791805/) explains
a different effect. At Z = 1e-11, the mass unassigned to individual
elements dominates the wind metal budget through the first million
years sampled here. Both gravity models use that convention for
enriched stars. The absolute contribution depends on the amount of
mass lost in winds, the local gas mass and the age distribution.
Measure the response of gas cooling before attributing differences
in a matched zoom to gravity. These tests do not predict a change
in the radial acceleration relation.

## Effect of the wind residual on gas cooling

We [replayed the cooling step](results/peak_wind_cooling_1791850/)
at twelve deliveries from three young stellar particles and
[rechecked the analysis](results/peak_wind_cooling_check_1791855/).
Excluding the mass unassigned to individual elements from the
current wind contribution to cooling changed the final T/μ by
at most 3.79e-13 in relative terms. The cells contained 6.47 to
6.77 billion solar masses of gas each. This large dilution matters.

At the same densities, temperatures and time intervals, we also
replaced part of the gas with one million years of winds from
a hypothetical stellar population with an initial mass equal
to 1 per cent of the gas mass. Across the eleven abundance knots
the largest relative change in final T/μ was 8.66e-6. These are
single-step responses at fixed mass. They leave the cumulative
response in a resolved galaxy open. Prioritize the matched zooms
and repeat the measurement where wind ejecta mix with much less
gas. The result supplies no calibration of the primordial transition.

## Native ΛCDM stellar returns with a loaded black hole

The [eight-rank experiment](results/peak_l_p3_audit_1791961/) verified
individual primordial mass and energy transfers with and without AGN
heating. The common state before the first positive AGN event had 75
stars. At that time the heated gas received 7.71e57 erg and the control
received zero. The time steps differed after this event. Both fresh
runs used the Population III build from 1791684 on the same small
synthetic box. Their 4752 element records passed the local checks.

## Continuing stellar mass loss through the first AGN heating episode

The native ΛCDM code now has an experimental MPI restart option.
The [isolated build](results/peak_lmpi_build_1791971/) uses 18 gas
fields and `RAR_POPIII_L_MPI=1`. Ordinary builds keep the previous
restriction on primordial feedback. QUMOND uses its own checkpoint
format. The new option requires the native adaptive birth map, a
complete HDF5 output, fixed MPI size and saved Hilbert ownership.
The reader compares the stellar model, yield tables, birth thresholds
and AGN efficiencies before allowing further primordial ejecta.
The tests use identical namelists apart from the restart number.
This check of selected fields cannot detect every possible change
of subgrid physics.

Grammar 1792182 used the same synthetic gas and CDM box as 1791957.
The source has no metallicity floor. Stellar feedback, enrichment,
cooling and AGN heating were active. The calculation began at z = 49
with one prescribed black hole and no further seeding. The large star
formation efficiency (0.3) makes the short experiment possible.
The two trajectories used eight ranks, one thread per rank and the
same executable. The output thresholds were 0.024, 0.027 and 1.1,
with no adjustment of the time step. The last threshold lies beyond
the test. Two dumps, a protected copy and one resumed dump used
about 177 MB.

At the first output (step 2, a = 0.02455482946161398), the gas had
yet to receive its first AGN heating pulse. At the second output
(step 4, a = 0.02802057902504448), both trajectories contained
960 CDM particles and 126 stars, up from 75 stars at restart.
The 51 new stellar IDs and their birth records agreed. The code
draws the number of stars from a Poisson distribution using the
cell position, level and step to initialize the random number
generator. The restart reproduced all 153 positive primordial
returns in the overlapping logs. Per star, each interval began
at the preceding stored age, bit for bit. The energy and mass
records, including the measured changes in the gas, agreed.
The common output precedes the source calls at step 4. The logs
also include the calls at that final boundary.

At the three common boundaries the black hole masses and the total
energy deposited by the AGN agreed. The first pulse delivered
7.706784229564329e57 erg. The stored time steps, all 18 gas fields
at matching grid positions and the measured stellar and CDM
particle fields agreed exactly. The maximum absolute difference
in any black hole coordinate was 1.11e-16 in box units. Its largest
velocity difference was 1.70e-21 in code units.

The [paired snapshots](results/peak_l_p3r_1792182/) and
[per-star comparison](results/peak_l_p3r_audit_1792203/) use two
different methods for matching particles. Each black hole cloud
particle has ID −1. The 2109 nearest neighbours across the periodic
box formed a bijection with a maximum separation of 2.23e-16.
All levels agreed and the largest relative mass difference was
9.74e-16 or less. The two sums over cloud masses differed by at most
9.93e-24 in code units. The other discrepancy involved the number of
repeated visits to particle slots in the tree before AGN heating
(2696 and 0 at restart). The inventory counts each slot only once.
The counts of repeated visits agreed at both subsequent boundaries.

Jobs 1792184 and 1792199 exposed a JSON type issue and a difference
in the combined cloud fields, respectively. The final analysis
1792203 splits those fields. The [five rejection tests](results/peak_l_p3neg_Z2pHNRKn/)
in 1792202 found the expected errors before integration for an
incorrect completion marker, a changed thermal efficiency, a changed
birth cut, enabling a low-metallicity floor and an incompatible
reader. Job 1792186 stopped at the fourth case because rank 6
reported code 192 before rank 0 printed its explanation. The
replacement requires a nonzero exit and the specific error, including
the explicit startup code for the floor test.

This short restart reproduced the local stellar and AGN sources.
No positive stellar return crossed an MPI ownership boundary.
The test cannot establish remote deposition, changes in rank
count or the fidelity of an evolving galaxy. Keep this build
experimental. The next useful check is an active return at a
domain boundary with a measured gas budget after exchange.

## Newtonian control at the ΛCDM peak

[Grammar 1790673](results/peak_n160_1790673/) wrote the l_PP baryon
control at step 160 (a = 0.01169987779057891), with 47,607,589 leaves
and an RMS acceleration of 9.4517e-8 in code units. The extra interval
provides overlap with the continuation 1791919. The direct force
comparison requires the QUMOND output at the matching epoch.

## How much of the radial inflow comes from coherent contraction?

The [mean inflow](results/peak_radial_velocity_1790832/) grows
approximately in proportion to radius in both baryon-only calculations.
To distinguish this behaviour from enhanced inflow at a particular
scale, we fit all three components of peculiar velocity in each shell
from R to 2R. We use comoving coordinates relative to the registered
centre and fit an intercept and the full velocity gradient G. This
allows translation, shear and rotation. We define the contraction
coefficient C = −tr(G)/3. A homogeneous contraction v = −C x gives
the same C in every shell. We exclude the Hubble velocity throughout.

The four radii are 24.41, 48.83, 97.66 and 195.31 comoving kpc/h.
The [ΛCDM peak](results/peak_shell_contraction_1792212/) and the
[QUMOND peak](results/peak_shell_contraction_1792213/) use separate
field translations. The analysis checked each shell against the
previous radial velocities and density contrasts. The wrapper in
077b2ef8 wrote its generic CONTRAST_TERMS_VERIFIED marker. The input
digests identify peak_shell_contraction.py and both result files contain
the gradient fits. Revision f70c1a52 gives subsequent fits a distinct
completion marker.

We fit the difference of the two baryon velocity fields directly
with cell volume weights. The resulting ΔC agrees with C(QUMOND)
minus C(Newtonian baryons) calculated separately. Both runs use the
same input fields and background. The stellar and sink inventories
are empty here. For the mass-weighted check on ΔC, we use a single
weight per cell from the common initial gas mass. For the two
individual velocities we also fit with each model's own gas mass.

At a = 0.01007596192292711 (z ≈ 98.25), C is positive for both
baryon-only runs. The [figure](results/peak_contraction_fig_1792229/contraction.pdf)
shows C in km/s per comoving Mpc/h. In its last row ΔC₁ denotes
the response in the innermost shell. The following percentages
use two different denominators. Column two compares C with its
Newtonian value at the same radius. Column three measures the
range of ΔC across the four radii relative to ΔC₁.

| Centre | ΔC / C(Newtonian baryons) | Range of ΔC / ΔC₁ | Largest change of ΔC under recentring |
|---|---:|---:|---:|
| l_PP | 8.71% | 0.0142% | 0.0305% |
| q_PP | 13.85% | 0.0392% | 0.0587% |

The velocity difference after removing the fitted bulk motion and
linear gradient has an RMS amplitude of at most 1.15% of the
difference after removing bulk motion alone. Thus the monopole of
the velocity gradient changes appreciably under the gravity switch,
but varies little with scale at these early times. This statement
allows shear in the response.

For ΛCDM at q_PP the innermost C was −1.697 in the initial fields
and −1.171 at the first output. The initial outward motion weakened.
The other three shells were contracting. The ΛCDM and QUMOND runs
start with different transfer functions and have different expansion
histories. The ratio of their contraction coefficients cannot be
attributed to gravity alone. These velocities precede the formation
of a rotating disc and do not measure a radial acceleration relation.

The [pilot comparison](results/peak_contraction_resolution_1792216/)
used a different normalization. We reproduced all 14 snapshots'
shell density contrasts and fitted the velocities at the same
comoving radii. The largest absolute fractional difference in ΔC
between L13 and L14 was 1.89e-5 across the two epochs. Halving the
early time step on L13 changed ΔC by at most 1.70e-6 in relative
terms. Shorter waves enter at L14, and these numbers do not bound
errors at later times or at the calibrated normalization.

A shift of the centre can move the fitted gradients together. To
measure the radial variation we therefore compute ΔC(R) − ΔC(2R)
using the same centre for both shells. [Grammar 1792232](results/peak_shell_offset_1792232/)
checked the first two shell pairs for six axial offsets of one L14
cell each. The last shell reaches the limit of the sampled cube,
so no offset is available for the outermost pair.

| Site | Inner radius (comoving kpc/h) | ΔC(R) − ΔC(2R) | Range with shifted centres |
|---|---:|---:|---:|
| l_PP | 24.41 | 3.101e-8 | 3.075e-8 to 3.126e-8 |
| l_PP | 48.83 | 1.245e-7 | 1.243e-7 to 1.247e-7 |
| q_PP | 24.41 | 9.815e-8 | 9.774e-8 to 9.850e-8 |
| q_PP | 48.83 | 3.921e-7 | 3.914e-7 to 3.927e-7 |

The sign survives the shifts. The innermost difference in the
pilot differs by +16.0% between L13 and L14 at the first epoch
and by −17.0% at the later epoch, relative to L14. On L13 the
full step gives a value 13.7% above the half step at the first
epoch. At 97.66 comoving kpc/h the corresponding differences
are +0.61%, −1.99% and −1.03%. A stable bulk contraction can
therefore coexist with much less certain radial structure.
The peak locations are two selected regions. These tests provide
no independent estimate of galaxy-to-galaxy scatter.

Grammar will read the existing outputs once the predecessor jobs
succeed. These analyses write small tables and no simulation dumps.
The last column combines both sites and earlier epochs.

| Target | l_PP analysis and dependencies | q_PP analysis and dependencies | Paired offsets |
|---|---|---|---|
| 160 | 1792222 after 1782492 | 1792223 after 1790654 and 1790674 | 1792234 |
| 320 | 1792224 after 1789434 and 1791919 | 1792225 after 1790736 and 1791920 | 1792235 |

## Does the extra gas accumulate near the peak?

[Grammar 1789254](results/peak_calibrated_segment_1789254/) recovered
the l_PP QUMOND integration after the node failure. It verified the
step 160 checkpoint at a = 0.01169987779 and finished step 161.
The checkpoint contains 47,607,589 leaf cells. The minimum time step
was 0.0425 and the maximum reported solver residual was 9.99993e-10.
The original path for 1782466 now points to this verified run.
The matched ΛCDM integration (1782492) and QUMOND continuation
(1789313) started from the restored dependency chain.

Here Q and N use the same baryonic initial fields, binary and
Λ-like background at each site. N uses Newtonian gravity with
baryons alone. The parent simulation determines the site label.
Neither column below measures a difference from ΛCDM. At step 160
Q continued from step 8 whereas N ran continuously from the start.
The [analysis](tools/peak_compression_mass.sbatch) checked 70 input
fields and the times of both outputs.

At fixed comoving radius R, ΔM is the enclosed gas mass in Q minus
that in N. We also subtract the mean Q minus N density in the shell
from R to 2R, multiplied by the volume inside R. This measures the
excess relative to the immediate surroundings. A uniform increase
cancels. For R = 195.3125 comoving kpc/h we obtain

| Site | Step | ΔM (solar masses) | After shell subtraction (solar masses) | Fraction of ΔM |
|---|---:|---:|---:|---:|
| [l_PP](results/peak_compression_mass_1792240/) | 8 | 151.071 | 0.0271 | 0.01795% |
| [q_PP](results/peak_compression_mass_1792241/) | 8 | 170.153 | 0.0795 | 0.04672% |
| [l_PP](results/peak_compression_mass_1792247/) | 160 | 69,570.034 | 11.329 | 0.01628% |

At l_PP the gas mass inside R grew by 147,122 solar masses in Q and
77,552 in N by step 160. The shell and the sphere show nearly the
same increase in mean density relative to N. The small difference
after subtraction needs a resolution test before assigning it a
physical interpretation. These apertures measure gas in fixed
volumes, well before a disc forms. They do not identify bound gas
or constrain the radial acceleration relation.

As a continuity check, we integrate the negative divergence of
the difference in mass flux over each sphere. We use a centred
fourth-order spatial derivative in supercomoving coordinates and
a trapezoid in time. The initial flux difference vanishes. At R the
two endpoints overestimate the measured increase in ΔM by about
0.33% over steps 0 to 8 at both sites. Over steps 8 to 160 at l_PP
they give 74,532 versus 69,419 solar masses (+7.37%). This check
samples only the endpoints and uses reconstructed fluxes. It cannot
measure the conservation error in the time-integrated solver fluxes.

Grammar 1792248 will repeat the step 160 test at q_PP after 1790641
and 1790674. Job 1792256 uses 1789313 and 1791919 for l_PP at step
320. Job 1792257 waits for 1790730, 1791920 and 1792248 at q_PP.
All four analyses use 3021b8df and read existing checkpoints. Each
requests one CPU, 6 GiB and 15 minutes and writes no simulation dump.

## Stellar ejecta at MPI domain boundaries

The previous restart runs placed the contributing stars and their
gas cells on the same rank. To test transport between ranks we linked
a [test wrapper](tools/peak_l_replay.f90) with the original objects.
The wrapper calls the native stellar feedback routine once. It measures
the change of each gas field on each occupied level and leaves the live
solution untouched. It rejects natural deposits on virtual or covered
cells in this fixture.

For each changed cell we identify its oct by periodic coordinates
and select the child by index. Where a neighbouring rank holds a
virtual copy, we put the measured increments on one such copy in
a separate array. Otherwise the increments stay local in the test.
The original reverse exchange returns the arrays to their owners.
Every owner must recover the same change in every field, including
the untouched cells. The independent [log analysis](tools/peak_l_replay.py)
matches the sending and receiving records, checks volume-weighted
sums against the stellar ledger and compares individual source records
to a run without the wrapper.

The [ΛCDM test](results/peak_l_replay_1792267/) used eight ranks
and the original 18-field build 1791971. It reproduced the source
records from the fresh run in 1792182. In 4,096 checks of owner
cells, 204 updates were nonzero. We replayed 182 of them from
neighbours on level 4. They carried 88.68% of the returned mass,
88.77% of the gas energy increment in code units and 88.79% of
the metals. All 18 increments agreed exactly at each owner.

The [QUMOND test](results/peak_q_replay_1792270/) used four ranks
and the original 19-field build 1791791. We copied the step 197
checkpoint of 1791797, including its low-metallicity lookup policy,
and advanced three intervals. All 287 stellar commit records agreed
with the original restart. The replay covered 24 of 29 nonzero updates
on level 7. These carried 99.99991% of the returned mass. All 19 fields
agreed exactly across 7,680 checks of owner cells.

Both runs began with the established z = 49 synthetic boxes or their
checkpoint. The effective files are under
`/gpfs/kjhan/RAR_QUMOND/runs/peak_l_replay_UY9JnHyo/trial/effective.nml`
and
`/gpfs/kjhan/RAR_QUMOND/runs/peak_q_replay_SbHphePJ/trial/effective.nml`.
Each specified one unreachable output at a = 1.1, tout = 1e100,
and 1e9 for both output and backup intervals. Neither wrote a new
snapshot or backup. The QUMOND input copy took 44,313,652 bytes.
The budget was 2 GiB per test with 137 TiB free. Both jobs used
16 GiB of RAM and had a 15-minute limit.

These fractions describe the coverage of two different tests. The
inputs and physics settings differ. In both cases each replayed cell
has one sender. The test exercises the original MPI transport routine
on measured increments. It cannot establish how often stars migrate,
how the code handles multiple concurrent senders to a given cell, or
how star formation affects the rotation curve of a resolved galaxy.

[Grammar 1792272](results/peak_replay_check_1792272/) rechecked the
original logs with the shared analysis. On each branch it rejected a
missing sender, a repeated sender, a changed mass increment, a wrong
child cell, a wrong sending rank and a missing receiver. All changes
were made in memory. The original logs were preserved.

## External field and tidal response at fixed gas density

At each of the six existing parent sites, we kept the inner gas
density fixed and replaced the outer density with that from the
other model. A cosine taper over eight cells and a compensating
shell conserve the total mass. The inner boundary lies at 28 or
44 cells. The gas has the same mean density in physical units in
the two models. We kept the original cosmology of the inner map
for each force calculation. We held the CDM contribution fixed at
its value from the direct sum over the ΛCDM particles.

[The calculation](tools/peak_parent_taylor.py) solves the periodic
Newtonian problem for each gas map and each exchange. Inside the
fixed region the difference between the two potentials is harmonic
up to numerical precision. Its linear part produces a uniform
acceleration. Its quadratic part gives the local tidal tensor.
We evaluate the nonlinear QUMOND source four times, using the
original potential with either term, both terms or neither. The
full exchanged potential gives the reference. A term can change
the QUMOND monopole even if it contributes no Newtonian monopole.
The tidal response includes the local geometry of the gas, and
the two responses need not add linearly.

We measure the inward flux per unit area from the enclosed source
of the second Poisson equation. This gives a spherical mean. We
do not reconstruct the full acceleration vector from the local
expansion. We use the same Gaussian weights as in the direct
particle comparison, with widths of 1, 1.5 and 2 cells and radii
of 2, 4, 6 and 8 cells. The six sites were selected in one box.
Different radii, widths and choices of boundary are correlated.

At z = 48.98, [Grammar 1792290](results/peak_parent_taylor_1792290/)
reproduced all 96 previous exterior exchanges at the two PP sites.
The largest relative residual of the Newtonian solves was 1.28e-12.
One cell spans 11.58 proper kpc. We compare the acceleration change
after each exchange with the approximation on the same map. Each
entry below is the Euclidean norm of the error divided by the norm
of the 144 full changes. The two gas maps were evolved separately.
Each row describes a QUMOND calculation on that particular gas map.

| Inner gas map | Uniform only | Tide only | Uniform and tide | Cases improved over uniform |
|---|---:|---:|---:|---:|
| QUMOND | 69.28% | 92.79% | 1.31% | 143 of 144 |
| ΛCDM | 28.07% | 91.99% | 2.35% | 143 of 144 |

The [figure](results/peak_taylor_plot_1792294/response.pdf) shows
both cuts. At q_PP and a radius of 46.32 proper kpc, a Gaussian width
of 1.5 cells gives an inward QUMOND acceleration of 1.043e-12 m/s²
on the original QUMOND gas. Exchanging the gas beyond 28 cells
reduces this to 4.955e-13 m/s². The uniform field predicts 5.550e-13
and including the tide gives 4.959e-13. For this site alone the
relative error of the combined prediction across both cuts is
0.185% on the QUMOND gas and 10.54% on the ΛCDM gas.

The [independent tabulation](results/peak_taylor_plot_1792294/audit.json)
finds 15 reversals of the ordering between QUMOND and Newtonian gas
plus CDM in 288 comparisons. No site and radius gives the same reversal
across both cuts and all three widths. The combined approximation gets
the final ordering right in 287 cases, including cases with no reversal.
These tests use the exact exterior potential to determine the external
field and its derivatives. Inferring those terms from incomplete mass
maps is a separate problem. The sites precede disc formation and cannot
support a claim about the observed radial acceleration relation.

Jobs 1792295 and 1792296 could not proceed after the parent failed.
[Jobs 1795178 and 1795179](peak_z9_recovery_2026-12-20.md) repeat
the analysis and plot after 1795177 succeeds. They use the same sites,
widths and radii in grid units. The physical scales change with the scale factor.
The analysis jobs read existing files and write no snapshots.

## What if only part of the surrounding mass is known?

[The finite aperture calculation](tools/peak_parent_reach.py) infers
the change in the external field from the difference between gas
density maps within 56, 72, 96 or 120 parent cells of each site.
It uses derivatives of the periodic lattice Green function. For
an incomplete aperture we remove the trace of the Hessian because
the zero mode of the partial mass difference would otherwise add a
spurious uniform source. We keep the original potential of the
unmodified gas and change only the estimated linear and quadratic
terms. Thus the test limits our knowledge of the perturbation.
It assumes that we already know the original potential.

We also use the full box to recover both terms independently of the
previous potential differences. Combining the density sums over the
whole box must reproduce the original Taylor predictions. For each
partial map we also use one exact coefficient at a time. This
isolates the cost of missing the uniform acceleration and missing
the tidal tensor in the nonlinear response.

[Grammar 1792298](results/peak_parent_reach_1792298/reach.json) verified
the full-box recovery. The table gives relative errors in the change
of inward acceleration. Each row combines 72 measurements with the
same inner map and boundary. The first column of estimates limits
both terms to 120 cells (1.39 proper Mpc). The next two restore
one term from the whole periodic box.

| Gas | Boundary in cells | Both limited | Full uniform field | Full tide | Both full |
|---|---:|---:|---:|---:|---:|
| QUMOND | 28 | 18.81% | 5.91% | 19.22% | 1.54% |
| QUMOND | 44 | 15.52% | 7.46% | 11.95% | 0.72% |
| ΛCDM | 28 | 19.68% | 2.50% | 20.59% | 2.44% |
| ΛCDM | 44 | 35.34% | 3.96% | 37.11% | 1.92% |

Knowing the full uniform field improves the result in all four
cases. The tide matters even when the most distant gas mainly
changes the uniform field. These results depend on the box, the
constructed exchange and the chosen sites. They cannot set a
minimum survey radius for an observed galaxy. Job 1792300 repeats
the test after 1792295 at the later epoch with revision 90474688.

## Force split at the third zoom epoch

The two zooms use different output indices for the target
a = 0.01387312356273937. [The reader](tools/peak_zoom_dirichlet.py)
takes QUMOND output 3, Newtonian baryon output 2 and ΛCDM output 1.
The analysis checks the stored scale factor, particle and gas input
manifests available to the matched runs, and coverage of the central
128³ cube on L14. The density check requires all selected cells to
be marked leaves. The boundary contribution comes from the stored
potential. This diagnostic does not isolate an external Newtonian
field in the QUMOND calculation.

Jobs 1792302 and 1792303 use 32f29574 and wait for the density
checks in 1791925 and 1791927 respectively. They request one CPU,
8 GiB and 20 minutes each and write only tables and diagnostic files.

## Does the field at the centre determine the radial force?

The parent calculation used high-redshift gas. We ask a related
numerical question with the fixed DDO 154 disc. We use its stellar
light and gas column densities, with a stellar mass-to-light ratio
of 0.5 and an exponential gas scale height of 200 pc. We integrate
the vertical profiles over each cell. Every mesh uses the same
15.625 pc quadrature for the projected mass. We read no observed
velocities. The companions below are artificial sources. This test
does not constrain the actual environment of DDO 154.

The [driver](tools/peak_ddo154_tide.f90) solves six problems on one
symmetric octree in a periodic 256 kpc cube. It uses the fixed-epoch
lagRamses solver with a GMRES restart length of 200. The first
three sources are the disc, a Gaussian at x = 32 kpc with dispersion
3.2 kpc, and two Gaussians at ±32 kpc with half the mass each. We
set the mass so that an isolated point source would produce a
Newtonian acceleration of 0.003 a₀ at the origin. We measure the
actual field there by averaging over the eight central cells.
We then solve for the disc in a uniform field of this strength,
the disc plus one Gaussian, and the disc plus both Gaussians.
Symmetry cancels the central field of the pair. The tide persists.

The [ring analysis](tools/peak_ddo154_rings.py) averages the forces
on the two planes next to the mid-plane. We sample the inward
acceleration at 512 azimuths per ring. A constant acceleration
drops out of both the mean and the cosine coefficient at m = 2.
We report the square root of radius times the mean inward
acceleration as a velocity scale. Non-axisymmetric forces can
drive non-circular motion, so this scale alone does not predict
the observed velocity field.

For the single companion we compare the combined field with the
uniform-field solution. For the pair we compare it with the
isolated disc. These differences include direct tidal forces.
We also subtract the companion-only acceleration before converting
to velocity units. This second diagnostic is a finite difference
between solutions of a nonlinear equation. Newtonian superposition
provides a separate check with the same sources and geometry.

Grammar 1792330 (250 pc) and 1792331 (125 pc) use c734f86e.
Jobs 1792344 and 1792345 use 3540477a for the first measurement
and the comparison across resolutions. The finest region changes
with the cell size. A difference between these two runs therefore
includes a shift of the refinement boundary. Neither run by itself
tests convergence in box size or describes a galaxy forming in a
cosmological simulation.

### First measurement at 250 pc

The [central field](results/peak_ddo154_tide_1792330/checks.txt)
from the single companion is 0.00300984 a₀. For the pair each
component is below 10⁻¹⁵ a₀. Across all 12 rings, the largest
Newtonian superposition error is 1.22 × 10⁻⁹ or less relative to
the mean radial field of the disc. Reducing the azimuthal sampling
from 512 to 256 changes the QUMOND means by at most 1.11 × 10⁻⁵
in units of the isolated disc field.

The [outermost ring](results/peak_ddo154_rings_1792344/measurement.json)
lies at 7.639 kpc. The uniform field alone lowers the velocity scale
by 0.960 km/s relative to the isolated disc. The following values
give the additional changes for the indicated comparisons.

| External mass and reference | Combined solution minus reference (km/s) | After subtracting the companion-only force (km/s) |
|---|---:|---:|
| One Gaussian versus uniform field | −0.895 | −0.804 |
| Symmetric pair versus isolated disc | −1.512 | −0.230 |

The pair changes the total radial force despite the cancellation at
the centre. Subtracting its own force removes most of the difference.
For the single companion much of the difference survives subtraction.
The two columns therefore answer different questions. These values
are provisional pending checks of spatial resolution, refinement
boundaries and periodic images.

### Boundaries and periodic box at 250 pc

We moved the edge of the finest region in the plane from 10.5
to 12.5 kpc ([1792364](results/peak_ddo154_tide_1792364/)). In a
separate run we doubled the periodic box from 256 to 512 kpc at
the original edge ([1792365](results/peak_ddo154_tide_1792365/)).
Both used c734f86e with the original companion mass, distance and
dispersion. The uniform control in each run uses the central field
measured in its own periodic volume. The larger box also changes
coarse sampling of the exterior.

[Grammar 1792366](results/peak_ddo154_rings_1792366/report.txt)
reports the maximum absolute changes in the velocity differences
across the twelve rings, in km/s. Each column compares a single
change with the baseline at the same cell size.

| Difference | Wider refined region | Larger periodic box |
|---|---:|---:|
| Uniform minus isolated disc | 0.00107 | 0.01316 |
| Single minus uniform | 0.00091 | 0.01757 |
| Pair minus isolated disc | 0.00382 | 0.02055 |
| Single minus uniform after force subtraction | 0.00059 | 0.00566 |
| Pair minus isolated disc after force subtraction | 0.00061 | 0.02734 |

The subtracted pair signal is sensitive to the outer boundary.
At the last ring its magnitude changes from 0.230 to 0.257 km/s.
The difference of the combined solutions at that ring changes
from −1.512 to −1.491 km/s. A small shift in the combined result
need not imply a comparably small fractional shift after subtraction.

### Halving the cell width

The [125 pc solution](results/peak_ddo154_tide_1792331/checks.txt)
had a maximum relative Newtonian superposition error of 4.62 × 10⁻⁹
or less on the twelve rings. The [spacing comparison](results/peak_ddo154_rings_1792345/report.txt)
gives a maximum shift of 0.396 km/s in the speed of the isolated disc
across these rings. The changes in the differential velocities are
smaller. This cancellation cannot establish the absolute accuracy of
either curve.

| Comparison | At 7.639 kpc, 125 pc mesh (km/s) | Maximum change from 250 pc (km/s) |
|---|---:|---:|
| Uniform minus isolated disc | −0.9491 | 0.0108 |
| Single minus uniform | −0.8819 | 0.0134 |
| Pair minus isolated disc | −1.4979 | 0.0140 |
| Single minus uniform after force subtraction | −0.7911 | 0.0131 |
| Pair minus isolated disc after force subtraction | −0.2227 | 0.0070 |

### A change in the RAR at fixed baryonic acceleration

The numerator and denominator in the upper panel use the same
prescribed disc. We take the logarithm of the ratio of the mean
inward accelerations. For a RAR constructed with only the local
disc on the baryonic axis, this gives the vertical shift at
fixed baryonic acceleration. It does not include the companion
on the baryonic axis. We use the uniform-field control for one
companion and the disc alone for the symmetric pair.

The lower panel gives the change in the coefficient of cos(2φ)
for the inward radial acceleration. We take φ = 0 along the axis
of the companions. We normalize twice the angular mean of
g_R cos(2φ) by the mean radial field of the disc alone. Subtracting
the control coefficient matters because the refinement patches
around the two possible companions break the rotational symmetry
of the mesh even for an isolated disc.

Lines show the 125 pc calculation. Solid lines include the direct
companion force. For dashed lines we subtract the companion-only
solution before computing each statistic. Shading spans the four
mesh configurations and does not describe statistical uncertainty.

[Grammar 1792433, figure](results/peak_ddo154_effects_1792433/effects.pdf)
and [table](results/peak_ddo154_effects_1792433/effects.csv)
use the same 2.645 × 10⁹ solar masses in external material. The table
below quotes the last ring. The range is the maximum minus the minimum
across all four numerical configurations.

| Comparison | Shift at 125 pc (dex) | Range (dex) | Change in cos(2φ) at 125 pc (%) |
|---|---:|---:|---:|
| Single versus uniform | −0.01370 | 0.00029 | −7.90 |
| Pair versus isolated disc | −0.02301 | 0.00035 | −13.57 |
| Single after subtraction | −0.01228 | 0.00037 | +4.08 |
| Pair after subtraction | −0.00338 | 0.00054 | +6.09 |

For the pair, the small residual in the azimuthal mean coexists
with a larger angular modulation. Its coefficient changes sign
when we subtract the field of the companions. The subtraction
isolates a response to adding the disc in this numerical experiment.
It is not an observational correction. The uniform field at the
origin does not suffice to reproduce the combined field elsewhere
in these tests. The size of the effect in a zoom depends on the
actual distribution of the surrounding mass and on the disc
response.

Grammar 1792490 uses c734f86e to halve the cell size again to
62.5 pc at the original box size. It requests one CPU, 24 GiB
and six hours. It writes diagnostic planes only. Job 1792491
uses 3540477a and compares all three spacings after a successful
solve. A failure to reach the fixed tolerance would leave the
third spacing unmeasured.

## Fresh q_PP initial conditions with a shared primordial population model

Grammar build [1793072](results/peak_qmpi_build_1793072/) passed its
coordinate tests through L24. It uses the same source (05719088) and
primordial stellar table (SHA-256 starting e8c8a899a64f96af) as the
[ΛCDM build](results/peak_lmpi_build_1791971/) from 1791971. Both
builds passed their input and artifact checks. The QUMOND executable
uses 19 variables, the Q MPI return path and the Chebyshev solver.
The ΛCDM executable uses 18 variables and the L MPI return path.

The one-step jobs start at z = 99 from the paired fields of 1790387.
They use revision 8c6ef8f4. Each deck adds only rar_early_gas_refine
to its verified L22 deck. The physics, stellar enrichment and sink
blocks agree after removing leading spaces. The runs keep the original
cosmologies, masks and refinement criteria, with no imposed metallicity
floor. Neither job reads a stellar population from an older checkpoint.

| Model | Grammar job | Effective input | Ranks | Total memory |
|---|---:|---|---:|---:|
| ΛCDM | 1793127 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_l_oL93S4Ah/effective.nml` | 8 | 256 GiB |
| QUMOND | 1793128 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_q_Eflk1yDJ/effective.nml` | 16 | 320 GiB |

Both jobs have a three-hour limit. Each uses noutput = 1, aout = 1.1,
tout = 1e100 and foutput = fbackup = 1e9. They expect zero dumps
and allow 8 GiB each for diagnostics. There were 136 TiB free.
The checks require the solver to acknowledge early gas refinement,
recover the original grid counts and tagged mass, and reach the
paired epoch. L22 sets a ceiling. Testing actual stellar births,
mass return and convergence of the inner radial force will require
later epochs. The pre-existing trajectories continue separately.

## Compare stored stellar yields at a common scale factor

The [reader test](results/peak_qpp_p3_check_1793171/) ran on Grammar
using e797299b. It read two existing stellar arrays and appended
synthetic MPI restart parameters to the complete one. Both valid test
records passed. Seven negative controls failed as intended, including
a one-step change in the floating-point representation of the final
Population III entry. These tests establish how the reader treats its
inputs. The new checkpoints must still pass independently.

Each checkpoint must reproduce all 5,459,848 source values from the
original ΛCDM checkpoint, including the final 1,593 Population III
values. The reader also checks the original 5,458,255 common values
against the earlier QUMOND file. It checks the MPI metadata separately.
Version 15 records the QUMOND restart policy. Version 16 records the
native policy and includes the domain count, birth thresholds and
AGN efficiencies. The reader requires the stored early gas level
and fraction to be 22 and 0.5 in both files. The QUMOND file must
also record mode 127 and both comoving source widths of 2⁻²¹ box lengths.

Grammar 1793174 requires 1793127, 1793128 and 1793171 to succeed.
Grammar 1793175 requires 1793174 to succeed and checks its HDF5 epoch.
Both integrations start at z = 99 with revision e797299b of the runner.
Each has noutput = 1, tout = 1e100 and fbackup = 1e9. There are no
scheduled backups. Available space was 136 TiB.

* QUMOND uses `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_epoch_q_1793174/effective.nml`.
  It requests 16 ranks, 320 GiB and five hours. With aout = 1.1,
  foutput = 8 and nstepmax = 9 the step-eight dump uses an estimated
  12–16 GiB. The job budget is 32 GiB.
* ΛCDM uses `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_epoch_l_1793175/effective.nml`.
  It requests eight ranks, 256 GiB and six hours. With match_aout,
  aout = 0.01007596192292711, foutput = 1e9 and nstepmax = 16, the
  single matched dump uses an estimated 16–22 GiB. The budget is 40 GiB.

Grammar 1793200 follows 1793175. It reads the two verified snapshots
and repeats the measurement from [1790536](results/peak_qpp_compare_1790536/)
using f21c940d. It compares velocity and acceleration increments at
separations of 1, 4 and 16 L14 cells, with three cuts on distance
from the mesh boundary. It checks sample sizes and reports changes
in both rms amplitudes, their ratio and the cosine between the vector
increments. The job requests one CPU, 32 GiB and 45 minutes and writes
small tables only. Agreement would test sensitivity to this change
in the setup before stars form. The two calculations share the same
initial resolution, so this test cannot establish force convergence.

### Native first interval

[Grammar 1793127](results/peak_qpp_p3_l_1793127/) passed. The integration
took 538.329 s and reached a = 0.01000222816632185. The gas mass in box
units was 0.156513330720875. The relative error in the mass of tagged
gas was 1.62 × 10⁻¹⁴. As in the [previous L22 test](results/peak_qpp_deep_l_1791225/),
the initial grids extended through L14 and the full box contained
49,970,817 CDM particles. This count includes material outside the
target and gives no measure of the bound population of a galaxy.

Both tree audits reported eight point and leaf ownership discrepancies
after movement. The particle IDs and grid and cell owners matched the
previous test in both records. All eight particles were on the rank
that owned their grid and the cell map agreed with its centre owner.
No grid ownership error was recorded. The aggregate fingerprints
agreed in all four records. The audit did not enumerate every particle
ID. Neither stars nor sink clouds were present. No dump was written.

## Restoring the first matched pair with early gas refinement

Revision 9c7b16bf uses each checkpoint's own binary, original MPI size,
Hilbert domains, birth threshold, shared stellar model and source files.
It requires a successful stellar identity comparison inside lagRamses.
The tests leave the pre-existing trajectories intact. Each job has
a two-hour limit and an additional file budget of 2 GiB. At staging
there were 135 TiB free. Each effective file has nrestart = 1,
noutput = 1, aout = 1.1, tout = 1e100 and foutput = fbackup = 1e9.
Neither job schedules a new dump or backup.

* QUMOND 1793285 follows 1793174 and uses 16 ranks with 320 GiB.
  The input is `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_resume_q_1793285/effective.nml`.
  The run restores step 8 and executes step 9 again. Its reference
  is the continuous ninth interval in the same integration. The checks
  compare clocks, leaf counts, rms accelerations, solver residuals
  and gas inventories including the cooling calls through L22.
* ΛCDM 1793286 follows 1793175 and uses eight ranks with 256 GiB.
  The input is `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_resume_l_1793286/effective.nml`.
  The run restores step 9 and evolves through step 10. It checks the
  saved gas tracer against an independent sum over the leaf cells,
  the recovered initial particle level, CDM mass and counts, and the
  stellar source and cooling sequence. There is no uninterrupted
  tenth interval for this branch. The free step after the matched
  output need not end at the QUMOND epoch.

Both jobs report the extrema of hydrogen number density and T/μ
over the input checkpoint's leaf cells. The calculation uses the
specific internal energy, the adiabatic index and the snapshot units,
with constants from the linked cooling module. These are box-wide
ranges before the new interval. They do not describe a resolved ISM.

### First paired interval at q_PP

[QUMOND 1793128](results/peak_qpp_p3_q_1793128/) passed in 1169.390 s
of integration. It reached the same scale factor as
[ΛCDM 1793127](results/peak_qpp_p3_l_1793127/), a = 0.01000222816632185.
Both checks used the same registered site, input mask and solver source
revision. The QUMOND grid had 47,607,589 leaves. Its largest relative
Poisson residual was 9.94604 × 10⁻¹⁰, just below the 10⁻⁹ limit. This
measures algebraic convergence. It gives no bound on the spatial error
in the force. The QUMOND summary matched the [earlier L22 summary](results/peak_qpp_deep_audit_1791343/summary.json)
byte for byte. Neither run wrote a snapshot or had a stellar population.

The [initial mass integral](results/peak_qpp_p3_q_1793128/tag_mass.json)
uses the L14 mask weighted by each model's own 1 + δ_b. Expressed as a
fraction of all baryons in the box, the marked gas initially contributed
6.8507234 × 10⁻⁶ in QUMOND and 6.9273007 × 10⁻⁶ in ΛCDM. The QUMOND
value is about 1.1 per cent lower before either calculation evolves.
The two runs share phases and the target mask but have different density
transfer functions. The raw ΛCDM tracer in code units uses total matter
as the denominator. Comparing it directly with the QUMOND number would
confound the gas fraction with the density contrast.

The relative discrepancies from the respective initial integrals were
2.43 × 10⁻⁸ and 1.62 × 10⁻¹⁴. The tracer follows gas and does not measure
accretion into a fixed aperture. Compare gas masses in the same spatial
aperture to their own initial values, and use the matched Newtonian
baryon control to identify the response to changing the force law.

## Gas passing through a fixed sphere

A region may gain mass from compression or because a density gradient
passes across its boundary. We compare the two effects with the same
initial fields and first outputs used for the mass histories. The
calculation uses the earlier calibrated runs at both sites. No
Population III star has formed at these epochs.

[The analysis](tools/peak_gas_translation.py) integrates the continuity
equation over a sphere at a fixed comoving position. Let ρ = 1 + δ_b,
u be the peculiar velocity in supercomoving units and U the instantaneous
mass-weighted mean of u within the sphere. Then

```
−∇·(ρ u) = −ρ ∇·u − U·∇ρ − (u − U)·∇ρ .
```

We measure each term on the L14 grid. From left to right on the
right-hand side these are compression, bulk translation and advection
relative to the bulk. The choice of U redistributes the last two terms.
We repeat the split with U measured inside twice the radius for the
four inner spheres. No sphere follows a fluid element.

For each model we integrate the source at the two endpoints with the
trapezoid rule and the model's own elapsed supercomoving time. We
measure the mass change independently from the two density fields.
The difference from the flux estimate includes temporal sampling
and differences between the reconstructed and solver fluxes. A
separate remainder measures the failure of the discrete derivative
to obey the product rule. The two spatial estimates use second- and
fourth-order centred differences with a two-cell margin. Synthetic
tests cover uniform translation across a linear density gradient,
uniform contraction and a shift of the velocity origin.

The first analyses (1793350 and 1793351) stopped when the checkpoint
box length differed from the nominal 100 Mpc/h by 6.56 × 10⁻⁹ in
relative terms. Revision de0732d0 derives the length from the initial
cell spacing and Hubble constant, following init_time.kjhan.f90. It
requires the L8 and L14 inputs to imply the same size and the checkpoint
to agree to one part in 10¹³. The nominal size is checked at the precision
of the single-precision GRAFIC header. These changes affect the analysis
of existing outputs only.

### When more gas in a sphere need not imply contraction

[Grammar 1793366](results/peak_gas_translation_1793366/) and
[1793369](results/peak_gas_translation_1793369/) reproduced the earlier
mass changes in the 378.63 comoving kpc/h sphere. The interval from
z = 99 to z ≈ 98.25 spans 0.134511 in ΛCDM and 0.340000 in the two
baryon-only models in their respective supercomoving time units.

The table gives ΛCDM gas masses in solar masses. The measured column
comes directly from the density fields. The next three columns use
the two endpoint velocities. The residual is measured minus estimated
net change. The net estimate includes the small discrete product-rule
remainder, below 11 solar masses for these entries.

| Centre | R (comoving kpc/h) | Measured change | Compression | Translation | Relative advection | Residual |
|---|---:|---:|---:|---:|---:|---:|
| q_PP | 24.41 | 1,156 | −300 | 1,115 | −24 | 363 |
| q_PP | 48.83 | 6,356 | 409 | 5,731 | −403 | 617 |
| q_PP | 97.66 | 46,224 | 21,130 | 29,445 | −5,184 | 832 |
| q_PP | 195.31 | 363,682 | 236,294 | 175,991 | −48,800 | 207 |
| l_PP | 24.41 | 1,618 | 512 | 1,250 | −43 | −101 |
| l_PP | 195.31 | 433,092 | 437,870 | 29,068 | −35,368 | 1,520 |

In the innermost sphere at q_PP the translation estimate changes
from 1,115 to 1,122 solar masses when the bulk velocity uses the
sphere of twice the radius. The second-order net estimate is 845
solar masses, compared with 792 at fourth order. The residual of
363 solar masses exceeds the magnitude of the compression term.
These estimates alone cannot determine the sign of the gas mass
change in a frame that follows the mean flow.

### Measuring the mass after shifting the sphere

[Grammar 1793384](results/peak_gas_translation_1793384/) and
[1793386](results/peak_gas_translation_1793386/) used 9ec4acb2. All
fixed-sphere entries in the preceding two analyses were reproduced
exactly. We estimated one displacement per radius by integrating the
mass-weighted bulk velocity at the two endpoints. We measured the
initial mass at the original centre and the final mass at the displaced
centre. To apply a subcell displacement we interpolated cell averages
with either linear or cubic polynomials along each axis. Translating a
linear density gradient with a known displacement recovered the original
field in both tests. A separate test recovered a cubic polynomial.

The entries below are changes in ΛCDM gas mass in solar masses. R is in
comoving kpc/h. The two shifted columns use the same displacement
estimated from the velocity inside R.

| Site | R | Fixed | Shifted, linear | Shifted, cubic |
|---|---:|---:|---:|---:|
| q_PP | 24.41 | 1,156 | 558 | 122 |
| q_PP | 48.83 | 6,356 | 1,359 | 800 |
| q_PP | 97.66 | 46,224 | 17,691 | 16,612 |
| q_PP | 195.31 | 363,682 | 184,511 | 186,635 |
| q_PP | 378.63 | 1,771,414 | 1,290,807 | 1,308,192 |
| l_PP | 24.41 | 1,618 | 174 | 323 |
| l_PP | 48.83 | 7,765 | 3,934 | 3,529 |
| l_PP | 97.66 | 44,409 | 41,212 | 41,295 |
| l_PP | 195.31 | 433,092 | 405,008 | 403,898 |
| l_PP | 378.63 | 3,262,800 | 3,175,675 | 3,180,721 |

At q_PP the innermost displacement is 0.104 L14 cells. Estimating
the velocity inside 2R instead gives changes of 554 and 116 solar
masses. The interpolation choice matters more here than the bulk
velocity aperture. Gas can move across the boundary of a fixed sphere
even when the nearby flow expands. The small positive change after
shifting depends strongly on the interpolation. It cannot establish a
bound inflow rate.

For the gravity comparison we applied the **same QUMOND displacement**
to both the QUMOND and Newtonian baryon-only fields. Their initial
fields coincide. At 195.31 comoving kpc/h the QUMOND excess changed
from 170.15326 to 170.15315 solar masses at q_PP and from 151.07118
to 151.07210 at l_PP with cubic interpolation. The extra digits show
the numerical sensitivity to the centre. The relative change stayed
below 10⁻⁵ across both sites, all five radii and both interpolations.
This diagnostic tests the prescribed displacement at z ≈ 98.25. It
cannot establish spatial convergence or predict a disc rotation curve.
The existing controls use the earlier, pre-stellar configurations.
Their results do not validate the later stellar feedback calculation.

## A third potential for the initial guess at q_PP

The earlier [two-epoch test](results/peak_dual_speed_1777295/) reduced
the measured wall time by a factor of 2.10. Grammar build 1793431 uses
3cfd1e72 to test a third epoch. For each potential on an unchanged mesh,
mode 2 adds the latest first difference minus the preceding first
difference to the secant prediction. It does so only for consecutive,
equal time intervals. The history advances once per distinct time and
starts empty at launch, restart or a change in topology. This requires
two extra double precision values per owned leaf. The prediction enters
only the initial vector. Both Poisson solves still require the original
relative residual of at most 1e−9. The default and mode 1 are unchanged.

Grammar 1793447 uses d0cc997a after both 1793431 and 1793174 succeed.
Its input is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_quadratic_1793447/effective.nml`.
It starts at z = 99 from the same q_PP fields as 1793174 with 16 MPI
ranks, 20 GiB per rank and a three-hour limit. The only deck changes
stop after eight intervals and turn off the checkpoint. The audited
schedule has noutput = 1, aout = 1.1, tout = 1e100 and foutput = fbackup
= 1e9. It requests zero dumps (12–16 GiB each) and allows 4 GiB for
logs and diagnostics. Free space was 132 TiB.

The comparison excludes the two startup intervals and measures elapsed
time and summed iterations on intervals three through eight. It checks
the gas inventories, the volume-weighted RMS force and the density and
force on up to 256 leaves per rank against the existing checkpoint.
Node placement and the extra sample output can affect timings. A speed
gain in this pre-stellar test would still need confirmation after the
first changes in topology. Production runs continue with mode 1.

## Follow the q_PP fields from z = 98.25 to z = 84.47

Grammar 1793478 and 1793479 use 155509fb. Both require the early
comparison (1793200) and the two restart checks (1793285 and 1793286)
to succeed. They use the original executables from 1793072 and
1791971. Each job reads its own first checkpoint, verifies its inputs
against the one-step restart, and writes one new checkpoint. The
early gas refinement and the full primordial yields distinguish these
runs from the original L14 trajectories. The QUMOND solver uses the
two-epoch predictor, independently of the timing experiment.

Both files use noutput = 1, tout = 1e100 and fbackup = 1e9.
There were 131 TiB free at release. The aggregate estimate is 28–38 GiB
with a 72 GiB budget and no backups. Neither job requests an exclusive
node. Each has a 30 h time limit.

* QUMOND 1793478 uses 16 ranks and 320 GiB. The effective file is
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_z84_q_1793478/effective.nml`.
  With aout = 1.1 and foutput = 160, the job writes 12–16 GiB at step
  160. The final interval provides an overlap for a later restart.
  The comparison requires the original cap of 0.0425 throughout and
  checks the actual epoch, force residuals and leaf inventories.
* ΛCDM 1793479 uses eight ranks and 256 GiB. The effective file is
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_z84_l_1793479/effective.nml`.
  With match_aout, aout = 0.011699877790578905 and foutput = 1e9,
  the job writes 16–22 GiB. The expansion limit stays at 0.0009.
  Step 200 is a safety limit. The job must reach the specified epoch
  and reproduce the initial restart interval.

Both checks compare the stellar tables before and after the segment.
They require positive density and specific thermal energy on every
saved leaf and report extrema in physical units. This early comparison
assumes that neither stars nor sinks have formed.

Grammar 1793486 uses 1a09c677 and waits for 1793478, 1793479 and the
reader test 1793484. It compares increments across 1, 4 and 16 L14
cells. For a given depth cut every cell along a segment must belong
to the target in all four snapshots. The cuts are 1, 3 and 6 cells
from the edge of the available L14 grid. The analysis reads the
saved accelerations and peculiar gas velocities in physical units.

Let D be the difference between the QUMOND and ΛCDM vector increments.
The analysis projects both c D₀ and D₁ − c D₀ onto D₁, dividing each
dot product by the squared norm of D₁ over the common segments.
For velocities, c = a₀/a₁ gives the decay of a freely moving peculiar
velocity. For accelerations, c = 1 gives the ordinary change. The two
projections must sum to one and either may be negative. This comparison
fixes comoving positions. It does not track gas parcels. Pressure,
advection, the different initial fields and elapsed proper times all
affect the interpretation. Neither epoch gives a galaxy rotation curve.

## First q_PP checkpoint with the full QUMOND stellar table

[Grammar 1793174](results/peak_qpp_p3_epoch_q_1793174/) completed nine
intervals in 2917.224 s. The step-eight checkpoint at a = 0.010075961922927113
contains 47,607,589 leaves and occupies 10,653,572,624 bytes for the
HDF5 file. The gas was positive in density and specific thermal energy.
The largest reported Poisson residual was 9.96324e−10. The median time
after startup and before writing the checkpoint was 233.25 s.
The 5,459,848 shared entries matched the reference, including all
1,593 primordial entries. No stellar or sink particle was present.
The metadata describe the feedback prescription before its first use.
Jobs 1793175, 1793285 and 1793447 began after this check passed.

## Dependence of the environmental force test on halo symmetry

[Grammar 1793503](results/peak_ddo154_companion_1793503/) eliminates
the contribution from a single ideal spherical companion at its
specified centre. The angular projection also rejects an arbitrary
central radial force. A spatially linear tide can absorb part of the
remaining signal. The lower bound from one harmonic is 0.350% on
the 125 pc mesh after fitting that tide.

[Grammar 1793519](results/peak_ddo154_companion_1793519/) uses the
full angular dependence and allows the primary to have independent
radial and azimuthal harmonics on each ring. The lower bound falls
from 1.743% for a primary with no angular dependence to 0.496% for
order two and 0.169% for order four. These figures refer to the
sampled force vectors. They do not measure a speed discrepancy or
distinguish QUMOND from a live ΛCDM simulation. In particular, a
cosmological comparison has to measure the shape of the primary
halo and identify other perturbers. The static test uses a prescribed
DDO 154 mass profile with an artificial perturber. The 62.5 pc
extensions are 1793507 and 1793527.

## Splitting the external mass at fixed host

Grammar 1793543 uses 405fc41a to check the single-companion and
two-companion configurations together on the first four static
meshes. Job 1793541 adds the 62.5 pc case after 1792491 succeeds.
Both read the two planes on either side of the DDO 154 mid-plane.
They request one CPU, 3 GiB and five minutes each. They have no
simulation outputs.

Each external source in the symmetric configuration has half the
original mass and the same shape. Its position is either the original
one or its rotation by π about the disc centre. In polar components
define E f(φ) = [f(φ) + f(φ+π)]/2. For any fixed host H, the linear
prediction for a single source is H + C. For the pair it is H + E C.
The even part of their difference therefore vanishes. A constant
acceleration drops out in either frame. The identity permits a
non-axisymmetric host. It requires the full companion density,
including any associated dark matter, to split in the prescribed way.

We measure the projected difference of the two QUMOND solutions,
using the gradient of the potential. We divide by the isolated
QUMOND disc mean at each radius. Half the rms of the projected
difference bounds the joint rms vector error from below for any
prediction satisfying this identity. This follows from the triangle
inequality and the orthogonality of the projection. All rings have
equal weight. The square of the mean radial difference, summed
over rings, gives the power that survives azimuthal averaging.
We compare that power with the total for the projected vector.
The Newtonian solutions on the same meshes test the numerical
cancellation independently.

We also remove the requirement of a shared halo. For each geometry
we subtract the mean Newtonian field of the prescribed baryons
from the mean QUMOND field. Multiplying the difference by R²/G
gives the enclosed mass needed in a spherical host halo in isolation.
The finite differences in mass divided by the corresponding volumes
give the densities of constant-density shells. This construction
matches the radial means at the sampled radii if the shell masses
are nonnegative. It imposes no relation between the two inferred
haloes. It does not constrain the angular field or provide a
dynamical model of a galaxy in equilibrium.

### How closely can a declining halo match both radial means?

[Grammar 1793547](results/peak_ddo154_split_fit_1793547/report.txt)
used 0fb51cf3. Job 1793562 repeats this measurement on the five
meshes after 1793541. Both read only the ring summaries.
The [figure](results/peak_ddo154_split_fit_1793547/difference.pdf)
shows the 125 pc case. Shading spans the four meshes, including
changes to the refined region and the box. It is a numerical range.
The plotted speed is sqrt(R times the mean radial gradient).
A gas velocity field would require a dynamical response model.

We use the mean Newtonian force of the entire prescribed baryon
distribution in each configuration, including the external source.
We add a spherical halo centred on the target disc. Write B for
R times the baryonic gradient and V for the QUMOND speed scale.
An error tolerance t in km/s imposes the following bounds at each
radius on halo mass M in solar masses, with G in consistent units.

    R [max(0,V−t)² − B] / G ≤ M(R) ≤ R [(V+t)² − B] / G

For a shared halo we intersect the two intervals at each radius.
The mass must increase or stay constant. To make the shell density
nonincreasing we require a concave mass profile as a function of R³,
including the origin. We take the cumulative maximum of the lower
limits and zero, then construct its least concave majorant. Its
slopes are nonnegative. If it violates any upper limit, no other
admissible mass can satisfy all limits. Bisection brackets the
minimum feasible t to better than 1e−9 km/s. This numerical tolerance
says nothing about the accuracy of the gravity calculation.

| Cell width | Single | Pair | Shared | Shared, density may rise |
|---|---:|---:|---:|---:|
| 250 pc | 0.0089 | 0.0075 | 0.1716 | 0.1716 |
| 125 pc | 0.0552 | 0.0473 | 0.1766 | 0.1665 |
| 250 pc, wider refined region | 0.0089 | 0.0075 | 0.1736 | 0.1736 |
| 250 pc, larger box | 0.0089 | 0.0074 | 0.1797 | 0.1797 |

Entries are minimum possible maximum errors over the 12 rings in
km/s. The bottom panel shows the larger absolute error of the two
configurations at each radius for one admissible solution at the
optimum. The optimum specifies a maximum over all radii. The radial
pattern of the errors need not be unique. The separate fits show
considerable sensitivity to resolution. The test uses no measured
rotation speeds, no companion dark halo and no evolving host.

### Resolution of the static response

[1792490](results/peak_ddo154_tide_1792490/solve.log) completed all
six pairs of field solves. [1792491](results/peak_ddo154_rings_1792491/report.txt)
compares the ring means on three meshes. The maximum change in the
isolated speed scale fell from 0.3961 to 0.0697 km/s between
successive refinements. Differential quantities are more stable.
For example, [1793541](results/peak_ddo154_split_1793541/summary.json)
gives the following results in the 256 kpc periodic box.

| Cell width | Pair minus single at 7.639 kpc (km/s) | Fixed host bound (%) | Mean power (%) | Second harmonic power (%) |
|---|---:|---:|---:|---:|
| 250 pc | 0.34321 | 1.0528 | 10.56 | 88.67 |
| 125 pc | 0.33307 | 1.0457 | 10.46 | 88.76 |
| 62.5 pc | 0.33483 | 1.0455 | 10.56 | 88.67 |

The largest change in the speed difference over the 12 rings fell
from 0.01015 to 0.00176 km/s. Doubling the box at 250 pc changed
the difference by up to 0.01614 km/s. The box and the outer boundary
of the refined region therefore remain relevant. At 62.5 pc the
Newtonian control gives a dimensionless bound of 8.2e−11. For
QUMOND the bound from the ring means alone is 0.340%. The radial
cosine and azimuthal sine coefficients of order two at the outer
ring are −3.80% and +3.14% of the isolated gradient. These signs
refer to the gradient convention, with the companion on the x axis.
The two power fractions refer to the part of the vector difference
that is even under a half turn.

The [five-mesh fits](results/peak_ddo154_split_fit_1793562/difference.pdf)
use the same plotting convention and include the 62.5 pc field.
[1793562](results/peak_ddo154_split_fit_1793562/report.txt) gives
minimum maximum errors of 0.06170 and 0.05394 km/s for separate
nonincreasing density profiles. A shared profile gives 0.18583 km/s,
or 0.16741 km/s if the density may increase. The small errors in the
separate fits and their variation with spacing limit the usefulness
of the azimuthal mean for this test.

For a single companion, 1793507 and
[1793527](results/peak_ddo154_companion_1793527/report.txt) produced
identical summary files. At 62.5 pc the outer S₂/g₀ is 2.9532%.
The rms bound after allowing a spatially linear tide is 0.3492%.
[Allowing angular structure](results/peak_ddo154_companion_1793527/angular.txt)
in the primary through orders 0, 1, 2 and 4 gives bounds of 1.751%,
0.949%, 0.496% and 0.167%, respectively. With order two the isolated
QUMOND disc gives 0.018% and the Newtonian disc plus companion gives
0.0037%. This motivates measuring the angular structure of the host
and the response of the gas in a live zoom before projecting the
velocity field along a line of sight. These tests by themselves do
not constrain a general ΛCDM halo.

### QUMOND restart from the primordial checkpoint

[Grammar 1793285](results/peak_qpp_p3_resume_q_1793285/summary.json)
used 9c7b16bf to advance one interval from step 8 on 47,607,589
leaves. The maximum solver residual was 9.77e−10. Both relative
changes in the restart force diagnostic were below 4e−14 in
absolute value. The largest relative inventory error was 2.33e−10.
This job wrote no new snapshots or backups. It tests the QUMOND
restart only. The ΛCDM restart and the paired fields have their
own checks.

## From acceleration to gas motion between the first two epochs

The [velocity analysis](tools/peak_gas_impulse.py) tests whether
the measured acceleration is consistent with the evolution of the
peculiar velocity. We read the 84³ leaf cells around each registered
mesh vertex at a = 0.01007596192292711 and 0.011699877790578905.
Every cell, including the two layers used for derivatives, must have
the L14 target flag. The four concentric spheres have radii of 8, 16,
32 and 40 cells. Each cell has equal weight. In one measurement we
remove the mean vector. In the other we also fit and subtract a
linear spatial gradient for every component. The latter suppresses
coherent contraction, shear and rotation. It can also remove a real
tidal response. We apply the same projection to each term.

In RAMSES supercomoving coordinates, let u be the gas velocity in
code units and τ the code time. For smooth flow in the absence of
stellar or sink sources we estimate

    u₁ − u₀ ≈ Δτ [F₀ + F₁]/2
    F = f − (u · ∇)u − ∇P/ρ.

Here f is the saved acceleration. The derivatives use comoving box
coordinates. Pressure follows from total gas energy after removing
the kinetic term, with γ = 5/3. Both sides use the final velocity
unit in m/s. The contribution from u₀ therefore equals the initial
physical peculiar velocity times a₀/a₁. We use each model's own
interval in code time before subtracting fields. A shared expansion
factor does not imply a shared time interval.

For a measured change D and a predicted contribution C we report
Σ(C · D)/Σ|D|². The sum includes the signed projection of the
residual. We also report the rms residual divided by the rms of D.
The difference between second and fourth order spatial derivatives
tests the sensitivity of the gas terms. Half the difference between
the two endpoint estimates of the gravity impulse measures temporal
variation. It gives no bound on the quadrature error. A residual can
include the use of two snapshots, the timing of the force, numerical
transport, and differences between the reconstructed pressure force
and the fluxes used by the code. No fluid element is followed.

### Sensitivity to the interpolation of gravity

[1793592](results/peak_gas_impulse_1793592/summary.json) measured
the effect of switching from Newtonian gravity to QUMOND in the
baryon-only runs at l_PP. Both used the same 70 input fields and
the same executable. This comparison isolates the response to the
switch, including subsequent changes in the gas. The two-endpoint
estimate missed the centred velocity change by 2.713% at all four
radii. The half swing in the estimated gravity impulse reached
22.2% of the change at radius 40. This prompted a second estimate.

The velocity and acceleration units in patch/cuRamses/units.f90
vary as a⁻¹ and a⁻³. In the second estimate we interpolate physical
acceleration linearly in a. We integrate the corresponding code
force using the expansion law in patch/cuRamses/init_time.f90,

    dτ/da = [a³ (Ωm + Ωk a + ΩΛ a³)]^(−1/2).

Let s = (a − a₀)/(a₁ − a₀). The two weights of the native gravity
fields are the integrals of (1−s)(a/a₀)³ and s(a/a₁)³ against dτ.
We use 16 Gauss–Legendre nodes and normalize the interval to the
saved clock. An Einstein–de Sitter case with physical acceleration
2 + 3a has an analytic integral. Pressure and advection keep the
same quadrature in both comparisons. Two snapshots cannot determine
which interpolation gives the true time history of the force.

[1793606](results/peak_gas_impulse_1793606/summary.json) uses
79856165. The measured velocity changes agree with the first
analysis at l_PP. The table reports the QUMOND minus Newtonian
baryon-only change in m/s. The errors are relative rms values for
the sum of gravity, advection and pressure, in per cent. The last
column applies the physical interpolation after removing the full
linear flow.

| Radius in cells | Centred rms | After linear fit | Native error | Physical error | Physical error after linear fit |
|---|---:|---:|---:|---:|---:|
| 8 | 5.918 | 0.00819 | 2.713 | 0.832 | 2.078 |
| 16 | 11.801 | 0.03262 | 2.713 | 0.832 | 1.079 |
| 32 | 23.562 | 0.12979 | 2.713 | 0.832 | 0.987 |
| 40 | 29.445 | 0.20268 | 2.713 | 0.832 | 0.983 |

The centred change grows nearly in proportion to radius. At 40 cells
the linear fit removes most of the signal. The rms change left over
is about 0.69% of the centred amplitude. This includes any departure
from a linear spatial gradient and depends on the size of the sphere.
The numerical experiment measures coherent peculiar motion in a
pre-stellar region. It gives no evidence for circular motion or for
a resolved feature in an observed rotation curve.

The following Grammar jobs use 79856165, one CPU, 10 GiB and up to
25 minutes each. They read existing outputs and write only summaries.
Each row specifies an afterok dependency. The second and third rows
include a Newtonian baryon control for the same input as QUMOND.
The last row uses the new runs with the shared primordial table and
the higher refinement ceiling. It has no Newtonian baryon control.

| Job | Site | Models | Dependency |
|---|---|---|---|
| 1793613 | q_PP | QUMOND and Newtonian baryons | 1790641 |
| 1793614 | l_PP | QUMOND, Newtonian baryons and ΛCDM | 1782492 |
| 1793615 | q_PP | QUMOND, Newtonian baryons and ΛCDM | 1790654 |
| 1793616 | q_PP | QUMOND and ΛCDM with shared stellar tables | 1793486 |

## First calibrated comparison at z = 84.47

[Grammar 1782492](results/peak_calibrated_lsegment_1782492/summary.json)
completed the ΛCDM trajectory at l_PP in 13,120.113 seconds.
It reached a = 0.011699877790578905 in 63 steps and wrote one
16,441,489,008 byte HDF5 file. QUMOND and Newtonian baryons reached
this epoch at step 160. The ΛCDM calculation recorded 50,538,895
leaves, 49,970,817 CDM particles across the full box, 441 cooling
calls and a maximum relative gas mass drift of 2.09e−9. The compact
manifest checks the archived inputs and results. The original
manifest also covers the logs and snapshot on Grammar.

[Figure](results/peak_early_gas_plot_1793659/gas.pdf) and
[derived values](results/peak_early_gas_plot_1793659/summary.json)
from 1793659 compare two distinct measurements at this site.

* Left panel. Net change in gas mass since z = 99 inside a fixed
  comoving sphere of radius 378.632 kpc/h. Both measurements use the
  registered centre. The changes include gas crossing the boundary.
  The ordinate is logarithmic and starts at 10⁴ solar masses.
* Right panel. Rms of the difference between two vector velocity
  changes at fixed comoving positions from z = 98.25 to z = 84.47.
  We subtract the earlier velocity scaled by a₀/a₁ from the later
  velocity. Solid lines exclude a bulk translation. Dashed lines
  also exclude the best linear spatial gradient. Each point uses
  all tagged cells inside the given radius, with equal weights.

The [mass history](results/peak_mass_history_1790888/summary.json)
gives the following gas masses in solar units, rounded independently.

| Model | z = 99 | z = 84.47 | Change |
|---|---:|---:|---:|
| ΛCDM | 4,903,323,567 | 4,978,441,962 | 75,118,395 |
| QUMOND | 4,600,538,121 | 4,601,609,829 | 1,071,708 |
| Newtonian baryons | 4,600,538,121 | 4,601,103,041 | 564,920 |

The initial mass difference accounts for 80.35% of the final
ΛCDM minus QUMOND gap. QUMOND accumulated 506,789 solar masses
more than the Newtonian control. This difference amounts to
47.29% of the QUMOND gain, yet only 0.1345% of the final gap
between cosmologies. Its sign reduces that gap. The
[density comparison](results/peak_contrast_terms_1790704/summary.json)
uses a separate 128³ cube and removes the mean. For 24.414 comoving
kpc/h blocks the signed projection of the initial density difference
on the final difference is 0.784. The corresponding projection for
the gravity switch is 0.00000556. Removing the spatial gradient
makes the latter projection small and negative. See also the
[two epochs](results/peak_calibrated_gap_1790720/summary.json),
[shell gradients](results/peak_shell_contraction_1792222/summary.json)
and [boundary contribution](results/peak_zoom_dirichlet_1791411/summary.json).

The [velocity comparison](results/peak_gas_impulse_1793614/summary.json)
uses 268,096 cells within 244.14 comoving kpc/h at the largest
radius. At z = 84.47 the centred QUMOND minus ΛCDM velocity has an
rms amplitude of 3.842 km/s. The scaled field from z = 98.25 gives
a signed projection of 0.763 on that final field. The rms of the
change between epochs is 982.08 m/s. Integrating the physical
acceleration alone leaves a relative rms discrepancy of 24.07%.
Adding advection and pressure reduces this to 4.65%, or 8.73%
after removing the linear spatial gradient. At the smallest radius
the corresponding values for the combined estimate are 14.32% and
26.92%. The estimate is less reliable on those scales.

Let A = Q − N, B = N − L and C = Q − L denote differences in
velocity change for QUMOND, Newtonian baryons and ΛCDM. Their
squared norms give 2 A · C = |A|² + |C|² − |B|². At the largest
radius |A|/|C| is 0.0300 and A · C/|C|² is −0.00921. After a linear
fit the amplitudes are 0.203 and 522.43 m/s for A and C. The
observed hierarchy in this early calculation depends on the chosen
initial fields, baryon-only background, mesh and fixed aperture.
A test using gas and stars in a bound disc requires later epochs.

## Two separate integrations at q_PP

[Grammar 1790641](results/peak_qpp_segment_1790641/summary.json)
completed the L14 QUMOND continuation. The step 160 checkpoint at
a = 0.01169987779057891 contains 47,607,589 leaves and occupies
10,653,559,552 bytes. The maximum solver residual was 9.9934e−10,
the median interval took 237.79 s and the job recorded 37,397.202 s
of integration. This output releases the Newtonian comparison
1793613 and the matching ΛCDM integration 1790654.

In the new sequence with early refinement through L22, the
[ΛCDM checkpoint](results/peak_qpp_p3_epoch_l_1793175/stellar.json)
at step 9 and [QUMOND checkpoint](results/peak_qpp_p3_epoch_q_1793174/stellar.json)
at step 8 differ by 1.73e−18 in scale factor near z = 98.25.
Both record the same digest for the 5,459,848 shared stellar
entries and for the 1,593 primordial entries. Neither contains
a sink. The ΛCDM run took 2508.873 s and recorded 52,235,093
leaves, 49,970,817 CDM particles and a maximum relative gas mass
drift of 1.30e−10. The ceiling of L22 does not specify the level
achieved in a galaxy. These runs have yet to test stellar production
or AGN feedback at this location.

### Does the baryon-only velocity response recur at the other site?

[1793613](results/peak_gas_impulse_1793613/summary.json) repeated
the estimate using the q_PP fields from steps 8 and 160. At radius
40 cells the rms of the QUMOND minus Newtonian change was 32.857 m/s.
After removing the linear spatial gradient it fell to 0.2368 m/s.
The corresponding values at l_PP were 29.445 and 0.2027 m/s. For
the q_PP centred change the relative rms discrepancy fell from
3.721% to 1.408% when interpolating gravity in physical units.
At l_PP the same comparison gave 2.713% and 0.832%.

| Radius in cells | Centred change at q_PP (m/s) | After linear fit (m/s) |
|---|---:|---:|
| 8 | 6.604 | 0.00956 |
| 16 | 13.169 | 0.03809 |
| 32 | 26.294 | 0.15166 |
| 40 | 32.857 | 0.23682 |

The same hierarchy holds at both selected positions in one
realization. The linear fit removes a combination of contraction,
shear and rotation. This measurement alone cannot identify their
individual contributions. Both sites use the same phenomenological
baryon-only cosmology for the force switch. The two positions do
not constitute a sample of independent galaxies.

### Stability of the first matched checkpoint

[1793200](results/peak_qpp_compare_1793200/stability.json) compared
the new q_PP runs at z = 98.25 with 1790536. The common cell
counts and pair counts match for every cut. Across nine measurements
per field, the largest relative changes in the QUMOND to ΛCDM rms
ratio were 6.91e−14 for acceleration and 1.89e−15 for velocity.
The largest absolute changes in the cosines were 1.42e−13 and
1.61e−15, respectively. This verifies the stability of the initial
statistics with the updated settings at fixed L14 initial resolution.
It does not measure convergence in spatial resolution or the effect
of a change in the stellar table after stars form.

## Restoring ΛCDM and testing a third potential

[1793286](results/peak_qpp_p3_resume_l_1793286/summary.json)
restored the nine-step ΛCDM output. The native tagged mass was
1.0842148978841074e−6 in box units. Summing the saved leaves gave
1.0842148978843569e−6. Step ten reached a = 0.01008502365984492
with 52,235,331 leaves. The largest reported relative gas mass drift
was 9.98e−11. The 468.872 s integration wrote no new snapshot.

[1793447](results/peak_qpp_quadratic_1793447/summary.json) used
a quadratic prediction instead of the secant prediction for the
two QUMOND potentials. For the six intervals after startup the
ratio of iteration counts was 0.6293. The ratio of measured times
was 0.9326. The largest relative change in rms force was 1.26e−12.
The L14 sample of 1,515 leaves gave a relative L2 force difference
of 9.36e−9. The largest solver residual was 9.995e−10. With one
placement per run, extra sample output in the trial and no change
in mesh topology, this test cannot establish an end-to-end speedup.
Use the original secant prediction for the matched integration.

## Extend the matched q_PP zooms to z = 71.08

Grammar [1793722](results/peak_qpp_p3_z71_check_1793722/) checked
9ac04683. It replayed the first two stellar records, the ΛCDM
one-step restore and unit conversion, and the earlier L14 QUMOND
segment reader. Each summary matched the original byte for byte.
The new check rejected both early files when linked under the
third output number. No actual step-320 field entered this test.

Jobs 1793734 and 1793735 depend on successful completion of 1793486.
This requires both z = 84.47 outputs and their paired analysis.
Each job uses the parent binary and MPI size, restores output 00002
with saved Hilbert ownership and writes output 00003. Neither
changes the initial realization, star formation, supernova and AGN
feedback, metals, heating, cooling, refinement or force prescription.
Radiation transport and dust remain disabled. No stellar or sink
population is expected at these early times. The analysis will
stop if either forms.

Both jobs use 9ac04683. Their effective inputs passed the schedule
and physics checks in their own directories. With noutput = 1,
tout = 1e100 and fbackup = 1e9 each schedules one new checkpoint,
no backup. At staging 137,892,458,397,696 bytes were available.
The total output estimate is 28–38 GiB with a 72 GiB budget.
The wall time limit is 40 hours per job.

* QUMOND 1793734 uses 16 ranks and 320 GiB. The file is
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_z71_q_1793734/effective.nml`.
  With aout = 1.1 and foutput = 320, the expected dump is 12–16 GiB.
  The last interval overlaps a future restart. The check compares
  the restored clock, rms force, source generation and gas inventories
  with the preceding run and requires the measured step-320 epoch.
* ΛCDM 1793735 uses eight ranks and 256 GiB. The file is
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_z71_l_1793735/effective.nml`.
  With match_aout, aout = 0.01387312356273937 and foutput = 1e9,
  the expected dump is 16–22 GiB. The step limit of 440 is a guard.
  Start from the step in the parent's inventory. Compare the restored
  tracer and mass with the input leaves and verify the matched epoch
  of the new file. No continuous overlap step exists for this branch.

Job 1793742 uses dec979c5 after both continuations succeed. It
checks that the shared checkpoint is the same file for each model
before comparing gas velocities and accelerations on common
comoving segments. It requests one CPU, 40 GiB and one hour.
It writes only the compact measurements. Cell counts can differ
from the previous comparison if the later mesh changes.

## Projected motion in the prescribed DDO 154 disc

[Grammar 1793825](results/peak_ddo154_los_1793825/report.txt) used
cfcdfc11. The calculation starts a pressureless disc on the circular
orbits of the azimuthally averaged isolated QUMOND field. At zero
time the external field switches on and stays fixed. We compare the
symmetric pair with a single companion. A common radial force brings
the Newtonian control to the same initial circular speed. This
idealisation tests whether the angular signal survives projection.
It does not describe the actual surroundings or orbital history of
DDO 154.

Let u and v denote the Eulerian changes in radial and tangential
velocity. Write Ω = V/R and S = Ω + dV/dR for the common rotation
curve. For each Fourier order m and physical acceleration difference
f (minus the corresponding potential gradient), the linear equations
at fixed R are

    (∂t + imΩ) u =  2Ω v + f_R
    (∂t + imΩ) v = −S u + f_φ .

Both perturbations vanish initially. The solution integrates the
forcing over a finite time with κ² = 2ΩS. Direct integration of
synthetic modes, including κ = 2Ω, agreed to 1.0 × 10⁻¹² km/s.
For a line of nodes at angle α to the companion, we measure
u sin(φ−α) + v cos(φ−α). This is the line-of-sight velocity
difference divided by sin(i) for a nonzero inclination i. The third
harmonic comes from orders two and four. A uniform acceleration
drops out at this order. A fit for systemic velocity, circular speed
and radial flow cannot absorb this harmonic with complete, uniform
ring sampling and known geometry. We checked the projection against
direct least-squares fits.

| Time (Myr) | Minimum at 7.639 kpc | Maximum at 7.639 kpc | Largest change from 125 to 62.5 pc |
|---|---:|---:|---:|
| 10 | 0.0030 | 0.0321 | 0.00013 |
| 25 | 0.0079 | 0.0792 | 0.00030 |
| 50 | 0.0182 | 0.1508 | 0.00051 |
| 100 | 0.0512 | 0.2521 | 0.00128 |

The entries are third-harmonic amplitudes in km/s after dividing by
sin(i). The extrema span viewing directions on the 62.5 pc mesh.
The last column also checks the rms over directions at all radii.
At 100 Myr, changing the slope estimate from the derivative of a
shape-preserving cubic to finite differences changed the projected
statistics by up to 0.0084 km/s. The Newtonian linear control gave
less than 3 × 10⁻⁹ km/s on this mesh. The two arrangements have
identical even Newtonian forces in polar coordinates by symmetry.
Neither this cancellation nor the fitted first harmonic constrains
how a live halo, pressure or an asymmetric gas distribution responds.

### Direct integration at fixed positions

[Grammar 1793839](results/peak_ddo154_trace_1793839/trajectories.json)
used 7517f644. In the disc plane we added the difference between
the perturbed and isolated acceleration grids to the circular force.
We subtracted the perturbing acceleration at the origin, fixing
the accelerating frame. The individual trajectories feel both odd
and even forcing. We integrated the polar equations of motion with
a fourth-order Runge–Kutta scheme and adjusted the initial coordinates
of circular orbits until they arrived at the same sampling positions
to within 10⁻⁹ kpc. This compares velocities at fixed positions.
The local inverse map had positive sampled Jacobians. This diagnostic
cannot exclude unresolved crossings.

| Time (Myr) | QUMOND range at 7.639 kpc (km/s) | Newtonian maximum (km/s) | Change on doubling samples and steps (km/s) |
|---|---:|---:|---:|
| 50 | 0.01472–0.14460 | 0.0000151 | 0.0000053 |
| 100 | 0.04858–0.20331 | 0.0000996 | 0.0000163 |

All amplitudes use the same projection convention as the linear test.
The last column rounds up the largest QUMOND change between 64 angles
and 32 time steps and 128 angles and 64 time steps. Only the 62.5 pc
field entered this orbit test. In the full calculation, the two
Newtonian perturbations need not cancel because each orbit samples
a different field along its path.

After 100 Myr, the largest departure from the linear prediction was
0.04882 km/s. The calculation extrapolates the circular speed near
the first and last ring. Excluding those rings reduced the departure
to 0.04439 km/s. In the single-companion case, a tracer moved by
as much as 0.522 kpc in radius. On reducing both perturbations to
one per cent and scaling the velocities back up, the largest departure
fell to 0.00056 km/s. This supports a dynamical origin of the discrepancy
within the prescribed model. The result depends on the accelerating
frame and the sudden application of a static perturbation. It does
not test the evolution of a self-gravitating gas disc.

### One viewing angle for the entire disc

[Grammar 1793857](results/peak_ddo154_view_1793857/common.json)
repeated the integrations with 0f48548d. For each ring it reproduced
the third-harmonic extrema from the complex coefficients by fitting
sines and cosines directly to the projected velocities. The
[figure](results/peak_ddo154_view_1793857/third.pdf) shows the range
over directions and the rms of the amplitude over those directions.
These ring amplitudes need not peak at the same viewing angle.

To assess the whole field we projected along two perpendicular
directions and accumulated a 2 × 2 matrix of their mean products.
We gave each ring and each azimuth equal weight. The square roots
of the two eigenvalues bound the spatial rms over single viewing
angles for the entire disc. For one sinusoid the rms over azimuth
equals its amplitude divided by √2. A synthetic pair of rings with
perpendicular principal axes tested the common-angle constraint.

| Time (Myr) | Third harmonic | Third harmonic, interior ten rings | All odd orders above one | Third-order fraction of odd residual power |
|---|---:|---:|---:|---:|
| 50 | 0.0198–0.0363 | 0.0212–0.0232 | 0.0294–0.0373 | 44.3–96.3% |
| 100 | 0.0450–0.0602 | 0.0448–0.0509 | 0.0526–0.0628 | 73.3–92.2% |

These are QUMOND spatial rms differences in km/s divided by sin(i).
Each power ratio compares the two projections at the same angle.
The Newtonian control at 100 Myr gave a third-harmonic spatial rms
of 0.0000074–0.0000297 km/s. Only the prescribed companion was split.
A real galaxy supplies one configuration. The split experiment
cannot measure the difference between the two configurations
observationally. The small velocity scale cautions against using
the peak force contrast as a forecast of detectability. A test on
an independent galaxy needs its measured mass distribution and
geometry, gas dynamics, the instrumental beam, velocity errors and
a halo population constrained independently of these harmonics.

## Separate the initial angular momentum from the response to gravity

[Grammar 1794080](results/peak_seed_spin_1794080/) compared the gas
at l_PP in four tapered spheres. At 60 cells the magnitude of the
QUMOND minus ΛCDM difference in specific angular momentum was
0.01368 kpc km/s initially and 0.01412 at a = 0.01007596.
The initial contrast persisted even when the two gas velocity
patterns matched, because the gas densities differed. The two
baryon-only gravity comparisons gave much smaller differences.
Changing the initial velocity changed that response, and the small
volume moments were sensitive to derivative order. Use these values
as initial conditions for interpreting later growth. A fixed sphere
can exchange gas with its surroundings and cannot measure a torque
from the difference between two epochs alone.

## Angular momentum between z = 98.25 and 84.47

[1794099](results/peak_spin_budget_1794099/) found that the difference
between QUMOND and ΛCDM increased at l_PP in all three tapered spheres.
At radius 40 cells the magnitude rose from 0.00780 to 0.01020 kpc km/s.
The transport term projects onto the vector change with coefficient
0.980, the gravity term with 0.098. The residual norm is 8.1% of
the change. These coefficients describe the two endpoint estimates
and allow cancellations. The ΛCDM gas dominates the measured moment.

The much smaller QUMOND minus Newtonian baryon response has a
relative residual of 79–124% at l_PP. At [q_PP](results/peak_spin_budget_1794101/)
the corresponding residual is 6.9–7.4% at the larger two radii.
The difference between sites precludes a general torque interpretation.
[Job 1794113](results/peak_spin_budget_1794113/report.txt) completed
after the [matched ΛCDM run](results/peak_gas_impulse_1795251/README.md).
At q_PP the QUMOND minus ΛCDM difference at radius 40 cells grew
from 0.03090 to 0.04590 kpc km/s. The projections of transport and
gravity on its vector change were 0.611 and 0.425. The residual norm
was 3.9% of the change. The two sites have different relative
contributions from gravity and transport even at the same radius.
All three analyses read existing data with one CPU and 10 GiB each.
They write compact summaries without snapshots or backups.

## Spectral moments of the pre-stellar gas

[Projection tests](results/peak_gas_los_1794235/) use both epochs
at l_PP and the baryon runs at q_PP. A potential flow and a rotating
flow produced identical spectra along one axis in the synthetic
control. Three orthogonal views at 0.25 km/s recovered the direct
neutral-mass angular momentum in the zoom data. Wider channels can
lose the very small antisymmetric moment even in the absence of
noise. Single-view gradients can also contain large symmetric terms.

The [l_PP profiles](results/peak_line_plot_1794286/profiles.pdf)
include the velocity range of Hubble expansion within each cell
in the right panel. Use this version in place of the earlier
cell-centre approximation. The spectra measure thermal and
kinematic contributions to a mass distribution in velocity.
They do not predict 21 cm brightness or imply a rotating disc.

## Does gas occupying the same initial volume contract in physical space?

We compare l_PP and q_PP between the outputs at z = 98.25 and
z = 84.47. We use the same phases within each site, with separate
density and velocity transfer functions for ΛCDM and QUMOND.
The Newtonian baryon calculation shares all 70 initial files with
QUMOND. It isolates the change of the force law in the adopted
phenomenological baryon cosmology. Each branch uses the elapsed
supercomoving time recorded in its own output.

We seed paths at the centres of all L14 cells initially within
8, 16 and 32 cell widths of the registered position. The earlier
impulse analyses supply the cell counts, snapshot identities and
units. We solve dx/dτ = v in box units by fourth-order Runge–Kutta
integration. We use trilinear spatial interpolation. For the cubic
Hermite interpolation in time we estimate the derivatives at the two
epochs from the gravitational field, advection and pressure gradient.
A linear interpolation uses just the two velocity fields. Neither
interpolation recovers the actual intermediate states.

Let J be the determinant of the derivative of the final comoving
position with respect to the initial position. Its volume mean over
the initial sphere estimates the ratio of final to initial comoving
volume. For the physical volume we multiply this ratio by (a₁/a₀)³.
We check the mass residual ρ₁(x₁) J / ρ₀(x₀) − 1 with comoving gas
densities and weights proportional to the initial gas mass.
Interpolation across the cell averages can affect both this residual
and the spatial derivatives. No trajectory leaves the measured cube
in an accepted calculation. The checks include a time-dependent
linear velocity field with translation and anisotropic expansion.
A negative comoving volume change alone cannot establish turnaround.

Grammar jobs [1795964](results/peak_path_1795964/volume.csv)
and [1795965](results/peak_path_1795965/volume.csv) completed.
The table uses an initial radius of 32 cells (195.31 comoving kpc/h)
and 137,376 starting positions per model. It gives percentage changes
with four integration steps and Hermite interpolation. The last two
columns describe the signed mean and the rms of the mass residual,
also in per cent.

| Site | Model | Comoving volume | Physical volume | Mean residual | RMS residual |
|---|---|---:|---:|---:|---:|
| l_PP | ΛCDM | −1.3064 | +54.516 | +0.00401 | 2.815 |
| l_PP | QUMOND | −0.02274 | +56.526 | +0.00000716 | 0.00000834 |
| l_PP | Newtonian baryons | −0.01174 | +56.543 | +0.00000017 | 0.00000591 |
| q_PP | ΛCDM | −0.6815 | +55.494 | +0.00118 | 3.546 |
| q_PP | QUMOND | −0.02083 | +56.529 | +0.00001253 | 0.00001259 |
| q_PP | Newtonian baryons | −0.00833 | +56.548 | +0.00000013 | 0.00000268 |

All six reconstructed volumes expanded physically. Both sites
exhibit compression relative to the background. Both show stronger
comoving compression under QUMOND than for the same initial baryons
in Newtonian gravity. The ΛCDM calculation has substantially larger
local mass residuals. Cancellations lower the mean error, so the
small signed mean cannot certify individual ΛCDM paths. Changing
the interpolation in time shifts the comoving volume change by up
to 0.0151 percentage points at this radius. Doubling the number of
steps from two to four changes it by less than 0.000008 percentage
points. We keep both sites for the later comparison. A field
selected by inflow at the start need not host a galaxy at late times.

### Checking a prediction against a withheld output

The Newtonian baryon run at each site also has a checkpoint at
z = 71.08 (step 320). We predicted the Eulerian velocity field at
step 160 from steps 8 and 320, using the actual time stamps. At
each site we compared the prediction with the stored velocity
field inside 16 cells of the same centre. We subtracted the volume
mean from both fields. The error is the rms norm of the resulting
difference. We also integrated trajectories with and without the
intermediate output, passing the displaced positions from the
first interval to the second when the output was included.

| Site | Measured rms (m/s) | Linear error (m/s) | Hermite error (m/s) | Comoving volume change through step 320 (%) |
| --- | ---: | ---: | ---: | ---: |
| [l_PP](results/peak_path_check_1795995/check.csv) | 7.795 | 0.30272 | 0.00486 | −0.02750 |
| [q_PP](results/peak_path_check_1795996/check.csv) | 5.736 | 0.22419 | 0.00360 | −0.01953 |

With Hermite interpolation, including step 160 changed the volume
ratio by −8.46e-8 and −6.07e-8, respectively. The rms differences
in final position were 0.000217 and 0.000118 cell widths.
These are differences between reconstructions. Only the velocity
comparison uses a direct measurement at the withheld time. The
smooth Newtonian control gives no error bound on the ΛCDM and
QUMOND trajectories.

Jobs 1796006 and 1796007 use revision c5c88da3 for the corresponding
three-epoch ΛCDM and QUMOND tests. They require success of 1789434
and 1790736, respectively. Each reads the existing checkpoints,
requests one CPU and 10 GiB for up to 25 minutes and writes no new
snapshot. The l_PP QUMOND parent 1789313 was still running at step
212 at 22:13 KST on 20 December. It had about 9.3 hours remaining
to finish through step 320. Several recent steps took about 1,295 s,
well above the roughly 310 s per step available. Slurm denied an
increase of the time limit. Do not infer a timeout until accounting
confirms the final state. The verified restart at step 160 is intact.

## Group 434 at the first common expansion factor

The revised 25 Mpc/h initial region includes 2,196 traced parent cells in
the design. Job 1802010 tests coverage of every one of their level-12
descendants in both initial fields. Job 1802011 stages the native inputs.
Jobs 1802012, 1802013, and 1802014 check the initial field moments and
the first hydrodynamic step in ΛCDM and baryon-only QUMOND, respectively.

Grammar accepted QUMOND job 1803416 after all three checks. It saves one
checkpoint at coarse step 160. The scheduled scale factor 1.1 is out of
reach. ΛCDM job 1803417 waits for that checkpoint and sets its single
output to the measured QUMOND expansion factor. Both runs disable backup
dumps. Each checks its effective namelist, input identity, binary,
available storage, and actual number of outputs. The runners use
revision 955ddc79. The run directories under /gpfs/kjhan/RAR_QUMOND/runs
are g434_epoch_q_1803416 and g434_epoch_l_1803417.

Scaling a measured checkpoint by the full initial grid extents gave
planning estimates of 37 GiB for QUMOND and 56 GiB for ΛCDM, with 58 TiB
free at submission. The runner recalculates each estimate from the native
first-step inventory before starting. The matched epoch supports a
comparison of early gas evolution. Galaxy identification and resolved
rotation curves require later outputs.

## Second matched checkpoint for Group 434

The registered continuation uses the revised G434 trace. It waits for both
first-epoch runs. It restores the executable, input views, physics settings
and parent checkpoint separately for each cosmology. The script verifies the
runtime configuration from the actual parent job, including the checksum of
the separately sourced file in the new G434 launch format. We compared the
batch scripts held by Slurm for G451, G470 and G434 with the expected
environment before submission. The existing G451 and G470 restart jobs keep
their previously submitted scripts.

| Model | Parent | Continuation | Output |
| --- | --- | --- | --- |
| Baryon-only QUMOND | 1803416, after matched ΛCDM 1803417 | 1803525 | One checkpoint at step 320 |
| ΛCDM | 1803417, after QUMOND 1803525 | 1803527 | One checkpoint at the QUMOND expansion factor |

The 25 Mpc/h runs use code revision 10101d3a for the continuation runner.
The restart reads output 00001 in place and writes output 00002 in a new
directory under /gpfs/kjhan/RAR_QUMOND/runs. The effective namelist is
effective.nml in g434_resume_q_1803525 or g434_resume_l_1803527. QUMOND
requests one unreachable scheduled output at a=1.1 and a periodic output at
step 320. ΛCDM schedules one matched output and disables periodic outputs.
Both suppress backups. The available space at submission was 58 TiB. The
previous planning estimates were 37 GiB and 56 GiB, respectively. The job
checks the measured parent size before starting and records the estimate
and currently available bytes in policy.json. Restart checks include the
saved gravity clock for QUMOND and overlapping gas and tracer inventories
in both models. This schedule alone establishes no later galaxy properties.
