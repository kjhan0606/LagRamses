# Group 434 QUMOND runtime to later epochs

The [24-step checkpoint](results/qumond_g434_adaptive_1764616)
reaches z = 94.521516 on 72,006,460 leaves with 16 MPI ranks.
The 15 steady steps following restart take a median 727.73 seconds
per step in the Grammar rank-zero log. The first restart interval
takes 1,613.07 seconds and is excluded from the steady cost.

For a spatially flat matter plus Lambda background with no
radiation term, the code time interval is the integral of
1/[a^(3/2) sqrt(Omega_m + Omega_Lambda a^3)] in a. The registered
background uses Omega_m = 0.0493017. Integrating between the two
verified checkpoints gives 1.359921 code time units, compared with
the measured 1.360000 in the integrator. The difference is small
for this runtime projection.

| Target z | Remaining code time | Steps at 0.085 | Days at the measured median |
| ---: | ---: | ---: | ---: |
| 49 | 24.341 | 287 | 2.42 |
| 19 | 47.742 | 562 | 4.73 |
| 9 | 59.496 | 700 | 5.90 |
| 3 | 69.525 | 818 | 6.89 |
| 1 | 73.406 | 864 | 7.28 |
| 0 | 74.806 | 881 | 7.42 |

The table models steady execution on the current mesh and at fixed
code timestep. It excludes queue and restart overhead, future
refinement, changing hydrodynamical and stellar constraints, and
increased gravity iteration counts. The table neither establishes
accuracy at late times nor forecasts a final completion date.

Grammar job 1765335 tests eight 0.170 steps against the existing
16 steps of 0.085 from the same step-eight QUMOND checkpoint at the
same final epoch. The run saves one new checkpoint and zero backups.
Job 1765341 compares corresponding native AMR leaf values at the
endpoint. It requires common leaf geometry and reports differences
in gas density contrast, velocity, specific internal energy, and
force inside and outside the original zoom mask. The earlier
[timestep test](results/qumond_g434_timestep_1764627) used two
fine steps at z near 98 and compared global diagnostics only.
The [completed endpoint comparison](results/g434_timestep_fields_1765341)
finds relative zoom-mask differences of 1.706e-5, 2.494e-5,
1.277e-4, and 8.350e-6 for density contrast, gas velocity, specific
internal energy, and gravity. These are normalized to the fine-run
fields. The matched local gravity-switch signal still requires the
Newtonian endpoint in job 1765503.

## Continuation to z near 86

Grammar job 1765622 resumes the fine QUMOND trajectory from
job 1764616 at coarse step 24 and integrates through step 72.
The run keeps the synchronized 0.085 timestep cap, level tracer,
mass-based refinement with level cap 13, and the 16-rank Hilbert
layout. The flat-background projection gives z = 85.87 after
48 steps at the cap and 9.70 hours of steady solve time on the
reference mesh. The measured endpoint, restart time, and any
changes to the timestep or leaf geometry require the run logs.
The job reserves 14 hours and 320 GiB.

The effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1765622/effective.nml`.
The audited settings retain `noutput=1`, `aout=1.1`,
`tout=1.0d100`, `foutput=72`, and `fbackup=1000000000`.
One new HDF5 checkpoint is due at the final coarse step. The
reference size is 15.43 GB and the run budget is 24 GiB. The
runner measured 188,644,308,549,632 available bytes before launch.
The calculation advances the prescribed QUMOND history at the
previously tested finer step while the independent local
Newtonian comparison runs.

Grammar job 1765633 is scheduled after the verified completion of
1765622. The runner reads the measured scale factor from the QUMOND
step-72 checkpoint and matches the first output of the standard
HLLC gas and CDM comparison to that scale factor. The CDM arm starts
from the existing z = 99 gas and particle initial conditions and
uses at most four coarse steps. The scheduled output is the measured
QUMOND scale factor, expected near 0.01151. The second scheduled
scale factor of 1.1 and both time outputs at 1e100 lie outside the
early run. Periodic dumps and backups use counters of 1e9.
The previously measured LCDM dump was 24.85 GB. The runner expects
one dump, caps the output at 48 GiB, and requires 100 GiB free before
execution. The effective namelist will be audited in the run
directory once the QUMOND endpoint is available.

Grammar job 1765635 depends on 1765633. It reads both checkpoints
and the registered gas initial conditions, then measures the
matched-epoch density power and gas energetics in the common
mask. The result verifies differences between the prescribed
histories at common redshift. The same-input Newtonian-baryon
comparison at z = 94.52 tests the gravity switch separately.

Grammar job 1765696 also depends on 1765633. It uses the existing
[gas resolution analysis](tools/g434_jeans_snapshot.py) on the same
checkpoints, with two CPU cores, 12 GiB and a 40-minute limit.
The analysis verifies the common initial refinement mask and
endpoint scale factor. It records the densest leaf and its position
on each occupied level, the count above the adopted star formation
density threshold, and the minimum gas-only Newtonian Jeans length
in units of cell width. It writes a JSON report and no snapshots.
The same diagnostic at [z = 94.52](results/g434_jeans_snapshot_1765520)
provides the earlier comparison. These measurements track when the
runs approach collapse and where additional resolution will matter.

### Runtime measured on the live continuation

At 05:07 KST on 17 December, Slurm reported job 1765622 running
after 4 hours 20 minutes. The live record had reached coarse
step 43 at z = 91.04895 on 72,006,460 leaves. The preceding
published Newtonian and QUMOND solves took 111 and 123 iterations
and reached relative residuals of 9.98e-10 and 9.48e-10.
The mass record remained at 1.0000000242608 in code units.
No stars or sinks were present at the recorded endpoint.

The first restart step took 1569.34 seconds. Steps 36 to 43
took 753.61 to 760.83 seconds per step with a median of 757.05
seconds. Extrapolating the recent timing to the 29 remaining
steps gives 6.10 hours of work from step 43 to step 72. The
result excludes the snapshot and scheduler delays. The
provisional execution costs of the following two legs are
25.7 and 24.6 hours at the same median. The workflow still
releases each standard-model counterpart only after the measured
QUMOND scale factor and checkpoint integrity checks pass.

The new [longitudinal velocity comparison](results/g434_matched_velocity_1766262)
uses the same first matched checkpoints as the density and
temperature analyses. Grammar will repeat it after the z-near-86,
z-near-66, and z-49 pairs. The table and the three Slurm
dependencies are recorded in the result directory.

### Newtonian baryon-only control at the same endpoint

The z = 94.52 density-site comparison found that the difference
in coarse gas density between the prescribed QUMOND and LCDM
histories was already largely present in the initial fields.
At fixed baryon initial conditions and expansion the contrast RMS
difference between the two gravity laws was only 0.0606 percent
of the cross-history difference at that epoch. The
[control archive](results/g434_matched_density_sites_1766340)
records the norm, peak positions and density-rank overlap.

Grammar job 1766351 tests one Newtonian step from the verified
step-24 baryon-only checkpoint in job 1765503. The checkpoint carries
16-rank Hilbert ownership and identifies its gravity as Newtonian.
Both this control and job 1765622 use the exact same executable.
The pilot uses 16 CPU ranks on one node, 320 GiB and a 90-minute
limit. It keeps the existing baryon-only gas, cooling, metal
enrichment, star and sink settings and dust and RT switches.
Its effective namelist at
/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1766351/effective.nml
sets nstepmax=25, noutput=1, aout=1.1, tout=1e100, and
foutput=fbackup=1e9. It saves no new snapshots or backups.

Job 1766352 will run only after the pilot passes the restart,
force and mass checks. It uses the original step-24 checkpoint
and the same 0.085 synchronized step for 48 steps. It requests
16 CPU ranks, 320 GiB and a seven-hour limit. The recent
Newtonian control median was about 367 seconds per step, for
an estimate of 4.9 hours before restart and output overhead.
The effective namelist is written at
/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1766352/effective.nml.
It sets nstepmax=72, foutput=72 and retains the same dummy
scheduled output and backup counters as the pilot. One
checkpoint at step 72, near z = 85.87, is expected to use
15.43 GB, with a 24 GiB file budget and zero backups. Available
space at the preflight was 186,532,124,164,096 bytes.

Job 1766353 waits for both the new Newtonian endpoint and the
matched LCDM and QUMOND pair analysis 1765635. It checks a
common scale factor and compares density contrasts and positions
on the same grid. The three-way result measures the response of
changing only gravity alongside the response of changing the
full prescribed histories. On the Newtonian control the fixed
background omits CDM. The pair 1765633 and 1765622 supplies the
standard-model comparison.

## Continuation from the z-near-86 checkpoint to z = 49

The next two jobs continue from the verified output of 1765622
with the same 16-rank layout, baryon-only expansion, physics and
0.085 synchronized timestep cap. The first uses aout = 0.015
(z = 65.667) and the second uses aout = 0.020 (z = 49).
Each records only the first completed step at or above its
target scale factor, with noutput = 1, tout = 1e100 and
foutput = fbackup = 1e9. The synchronized integrator can cross
the target within a step. The audit records the actual endpoint,
verifies that the preceding step was below the target, and
requires the snapshot header to match the final synchronized
state. The maximum of 160 additional coarse steps is an
independent runtime limit. If it is reached without the target,
the run does not pass the endpoint test.

The estimates for these legs on the early mesh are about
122 and 117 steps, respectively, or about 25 and 24 hours
at the earlier median. Each reserves up to 42 hours on
Grammar, whose partition limit is 48 hours. Both reserve
320 GiB on one CPU node. Expect one 15.43 GB checkpoint per
leg at the current mesh size, with 24 GiB per run allocated
to files and no backups. New refinement, changing cell
fractions, Poisson work, and further timestep reductions
can change the file size or runtime.

Grammar accepted job 1765639 after success of 1765622 and
job 1765640 after success of 1765639. Their pinned script
revision is `adb3e0b9` and available space at submission
was 188,640,449,789,952 bytes. The respective effective
namelists are written at
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1765639/effective.nml`
and
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1765640/effective.nml`
when each job launches. The audit code accepts the verified
eight-step wide-timestep log when the substituted target lies
in the final step and rejects the same log when the target is
beyond the saved endpoint. A [small four-rank execution](results/g434_aout_smoke_1765654)
also verified that a resumed QUMOND run crosses its aout threshold
once, writes one HDF5 snapshot, and terminates without backups.
These checks leave the long-run epoch and memory budget to the
dependent runs themselves.

## Readiness for a self-consistent galaxy evolution run

Astra 6.3 reviewed Paper II revision 795d22c and the tracked validation
records. The time-step comparison should resolve the gravity-law signal
on the common zoom region. The suggested provisional criterion is a
regional RMS numerical difference below 10 percent of the QUMOND minus
Newtonian baryon-only difference at the same epoch. Each ratio must use
the same physical variable, weighting, volume, and reference subtraction.
A field with a signal consistent with zero cannot pass a ratio-based
discrimination criterion. The 24-step Newtonian control records global
diagnostics without a snapshot. Its global force difference alone cannot
normalize local density, velocity, or force differences. An eventual
local comparison requires matching output fields or a matched reduction
from the Newtonian branch.

Grammar 1765493 measured the volume-integrated force norm of the
fine-step QUMOND checkpoint at z = 94.521516. The original zoom mask
contains 54,902,550 leaves and a code volume of 0.000900984. Its force
norm is 1.31627e-8 in code units, compared with 7.38536e-7 over the full
periodic box. The latter recovers the native publication log. The
reverse triangle inequality bounds the regional force difference below
by the regional QUMOND norm minus the global Newtonian norm, floored
at zero. The pending calculation uses the terminal Newtonian norm to
evaluate this lower bound and normalizes the timestep difference by it
only where the bound is positive.

The zoom region can have a vanishing lower bound even when the local
gravity signal is large. The matched Newtonian output mode therefore
retains one HDF5 snapshot after 24 coarse steps using the same initial
gas, MPI layout, timestep cap, and background as the preceding
Newtonian control. It uses a dummy scheduled scale factor of 1.1,
periodic output at step 24, no backups, and a 24 GiB disk limit.
The reference output is 15.43 GB. A dependent comparison requires
matching geometry and epoch and evaluates the regional timestep
difference divided by the QUMOND minus Newtonian difference for
density contrast, velocity, specific internal energy, and force.
Each ratio uses the same volume weighting on corresponding AMR leaves.
Grammar 1765503 launched with an audited effective namelist at
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1765503/effective.nml`
and 188,930,141,978,624 bytes available. Job 1765504 depends on both
1765503 and the QUMOND timestep field comparison 1765341. The
independent conservative bound runs as job 1765494 after 1765311 and
1765341 succeed.

Before a long evolution beyond incipient collapse, branch from the
same pre-collapse checkpoint and compare the gas at two resolutions.
Track whether the densest gas and the first star-forming region occupy
the same initial material region. Check the Jeans length, cooling time,
and entropy against refinement and integration scales, including
coarse-to-fine interfaces. A collapse supported only by boundary cells
or absent on refinement does not pass. Validate the mass, energy, and
metal inventories on the first actual stellar, supernova, sink, and
AGN events before using the simulated galaxy for an RAR inference.

### Collapse resolution in QUMOND

Astra 6.3 reviewed the step-72 gas diagnostic. Use convergence of
the collapse history to assess resolution. The four-cell criterion
comes from isothermal Newtonian gas tests and does not establish
resolved fragmentation in a QUMOND gas or in coupled gas and CDM.
Compare matched runs at three actual cell widths around the same
first collapsing material. At common scale factors measure the
first sustained contraction, dense gas mass, inflow and gas
profiles. Check convergence in timestep and distance from AMR
boundaries separately. For the resolution ledger retain mass and
volume fractions below four, eight and sixteen cells per Jeans
length, the positions of the densest gas, cooling time, pressure
and velocity divergence. The initial zoom mask remains a shared
control volume. Follow the gas that collapses as a separate check.
[Truelove et al. (1997)](https://doi.org/10.1086/310975).

In a patch dominated by a coherent nonzero Newtonian peculiar
field, write `y_b = |g_N,b| / a_0` and
`K_b = d ln(nu) / d ln(y)` at that field. The linearized
QUMOND Poisson operator multiplies the Newtonian Fourier response
by `nu_b (1 + K_b cos(theta)^2)`, with theta between the
wavevector and the background field. At a fixed epoch the
directional pressure-balance length equals the gas-only Newtonian
Jeans length divided by the square root of this factor.
The implemented simple interpolation function has
`K_b = -(nu_b - 1) / (2 nu_b - 1)`. The shortest local length
lies transverse to the field. Expansion still changes actual
growth through Hubble damping and the time dependence of the
background and the response.
[Milgrom (2010), section 5.2](https://doi.org/10.1111/j.1365-2966.2009.16184.x).

Use this length only where perturbations are small relative to the
background field and the field changes by little over a Jeans
length. Estimate the smooth field from synchronized first-solve
Newtonian accelerations. Test its stability in direction and
magnitude across smoothing scales and times. Mark nulls, saddles,
rapid cooling, self-dominated collapse, strong shear, and
unresolved coarse-to-fine interfaces as outside the diagnostic.
A homogeneous periodic background has zero Newtonian peculiar
field and supplies no direction for the linearization. The solved
QUMOND force and the Newtonian auxiliary field are distinct.
The existing serial composite continuum fixture tests a transverse
external field. Before using a directional proxy, verify weak
parallel and transverse waves with the same numerical operator and
integration path as the production runs. For zero-background
perturbations use finite-amplitude force and evolution convergence.
Report the numerical resolution as provisional until the collapse
history converges.

The [rank-local capacity audit](results/g434_oct_capacity_1765548)
shows that refining all currently finest cells once would increase
the owned oct count from 10.29 million to 64.47 million, above the
40.00 million allocation. With the present ownership the most
loaded rank has room for at most 7.94 per cent of its finest leaves
before allowing for ghost octs. The later spatial test is therefore
budgeted around the first collapsing material. The current
level-13 cap corresponds to 4.52 kpc at z = 0. Resolving nominal
100 pc cells at that epoch requires localized refinement to level
19 and a new runtime measurement on the resulting AMR hierarchy.
The [pre-birth restart test](results/qumond_cap_restart_1765577)
demonstrates that the cap can increase from 10 to 11 with preserved
Hilbert ownership and matching fields when the added level remains
empty. The [active-level fixture](results/qumond_active_cap_1765604_1765612)
then created level-6 leaves after restart and evolved on the new
mesh at a code step of 0.01. At 0.05 it stopped on negative raw
internal energy, so the test also confirms the need to check the
thermal state when adding a finer level. Once a
checkpoint has physical Bondi sinks, a cap change also needs
an explicit transition for their sampling scale.

At fixed epoch the Lambda-CDM comparison measures differences between
complete prescribed cosmologies. The same-input Newtonian baryon-only
arm isolates the gravity switch. Keep the Paper III comparison focused
on the vertical-force prediction and the admissible halo family,
including tracer weighting, tilts, and displacements. The early power
increase within QUMOND alone establishes neither an observational
model exclusion nor an evolved galaxy.

The [directional MPI wave calculation](results/qumond_directional_wave_1765807/)
now verifies the linear gain on uniform 32³ and 64³ meshes for
parallel, 45-degree, and transverse waves with an imposed Newtonian
field of 0.5 a0. The 64³ oblique wave with ten times smaller density
contrast trips the phantom balance check before publication. The
successful run constrains the harmonic force ratio for a coherent
nonzero background. It does not validate Jeans lengths in
self-dominated gas or near AMR interfaces.

## Standard-model comparisons at the two later QUMOND epochs

Both standard-model jobs repeat the verified HLLC gas and live CDM
trajectory from the original z = 99 GRAFIC fields. They pin the
same executable and subgrid settings as the earlier comparison.
Each starts after its QUMOND counterpart passes the endpoint and
checksum checks. The measured QUMOND scale factor, rather than
the nominal target, fixes the first standard-model output using
the existing exact-output-time option.

| Nominal redshift | QUMOND checkpoint job | LCDM job | Analysis job |
|---:|---:|---:|---:|
| 65.67 | 1765639 | 1766148 | 1766149 |
| 49 | 1765640 | 1766150 | 1766151 |

For each LCDM job the limit is 12 coarse steps and six hours on
one Grammar node with eight CPU ranks and 256 GiB. An earlier
HLLC run reached scale factors 0.01507 and 0.02051 after four
and seven coarse steps, respectively. Both jobs reserve one new
snapshot with an estimated 20.9–28.1 GB and a 48 GiB upper
limit. The effective namelists will be written at
/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_qumond_epoch_1766148/zoom/effective.nml
and
/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_qumond_epoch_1766150/zoom/effective.nml.
The audited two output entries include the measured target and
a dummy future value of 1.1. Both time entries are 1e100 and
periodic output and backup counters are 1e9. Expect zero backups.
The runner checks free space and compares the saved scale
factor before releasing the analysis.

Each dependent analysis uses two CPU cores, 12 GiB and a
50-minute limit. It reads the two verified checkpoints and the
original matched masks. It measures the gas density correlations
and spectra on a common grid, the mass and thermal inventories,
and the same Newtonian gas-only Jeans proxy in both histories.
It writes only diagnostic tables. The numerical settings and
selection stay fixed without using a measured later outcome as a
parameter choice.
