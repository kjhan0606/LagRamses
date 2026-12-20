# Group 434 QUMOND timeout recovery

Job 1765640 restarts at step 195 from output 00005 and targets
`a=0.020` in one new output, with a 42-hour limit ending at
2026-12-20 16:28:22 KST. Recent coarse steps took about 1800 s.
At step 213 the scale factor was 0.01566. These measurements suggest
a substantial timeout risk but do not determine the future step rate.

Job 1780974 is eligible from 2026-12-20 13:28:22 KST. Its pinned
script `g434_checkpoint_request.sbatch` requests 2 CPUs, 1 GiB and
5 minutes. It specifies no node count or exclusivity. It checks the
parent and application-step identities, recent timesteps, free space,
quota, existing output and signal history. Only if a conservative
forecast says the target is unlikely and enough time remains for the
write will it request one nonterminating USR1 output. The action needs
at most one approximately 24 GiB checkpoint and does not itself stop
the simulation. The calculation's original effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1765640/effective.nml`.
Its original output policy requests a single target snapshot. If a
checkpoint is requested and the original target is subsequently
reached, two new outputs can exceed that policy and the original
runner may fail its output audit. A late helper allocation may also
prevent any checkpoint. A queued helper is not proof of a saved file.

Job 1781009 has `afterany:1765640`, uses 2 CPUs and 4 GiB for at most
one hour, and does not alter the original run. If the normal parent
completion marker is absent, it checks complete outputs 00007 then
00006 against the prior checkpoint's model metadata, synchronized
QUMOND step and source generation, rank logs, and computes a file
SHA-256. It labels a passing result `restart_candidate_not_restart_validated`.
A real restart, source/particle inventory and force checks remain
necessary before continuing the scientific comparison.

The original stage 1778681 depends on `afterok:1765640`; 1778717
and 1778718 follow it. Both 1778681 and 1778717 were submitted with
`--kill-on-invalid-dep=yes`. On a parent failure or timeout they can
be cancelled, and a separately audited checkpoint does not repair
those jobs. Preserve the original data and rebuild the staging and
comparison chain against an independently verified resumed output;
do not present the existing dependency chain as recovered.

The checkpoint scheduler guard was tested against far-target,
near-target, insufficient-time, truncated-log and discontinuous-step
cases. The HDF5 audit accepted a synchronized synthetic candidate and
rejected a candidate with a mismatched previous QUMOND step. Neither
fixture is a live QUMOND restart test.

## Conditional restart and bounded continuation

Job 1781138 waits for the candidate audit with `afterany`. It skips a
normal parent completion, a target snapshot, or an explicit no-candidate
result. For a valid pre-target candidate it verifies the HDF5 hash and
runs one synchronous step using the original executable, 16 MPI ranks,
no extra dump, and no fixed node count. The receipt records its actual
rank-to-host placement. Endpoint thermodynamics and source inventories
are checked within the stated diagnostic scope.

Job 1781296 waits for 1781138 with `afterany`. It enters the pilot only
if the one-step marker and manifests pass. A second no-dump step in the
same allocation checks the initial state and rank placement again. The
remaining time and measured step costs set a conservative segment of at
most 48 steps. The job requests one output at the first of `a=0.020` or
the segment boundary. A USR1 warning two hours before the limit may
write a separate checkpoint. The budget allows two 24 GiB outputs and
4 GiB of logs, and the free-space check requires 104 GiB. A long step or
slow I/O can still exceed the warning interval.

Job 1781297 waits for 1781296 with `afterany` and independently audits
complete snapshots. It distinguishes a completed target, a completed
intermediate segment, and a timeout candidate needing a new restart
check. It does not submit a further segment or reconnect the cancelled
original LCDM chain. Neither the new checkpoint nor the actual resumed
trajectory exists at the time of this record. The continuation and
its two-output warning path have been tested on archived data and
synthetic cases, not on a live warned run.

## Read the verified epoch after recovery (20 December)

Grammar 1791876 depends on `afterok:1781297`. It independently reads
the step and scale factor from the final verified output, including
when a warning produced an earlier dump. The script distinguishes a
segment from the target. A skipped or incomplete audit yields a hold.
The job neither changes the original dependencies nor starts LCDM.
[An archived pair](results/g434_verified_epoch_1791873/) passed the
snapshot checks but the LCDM trajectory failed before cooling.

## Isolate the ΛCDM reconstruction choice

Grammar 1791896 uses runner 9c3863be and the binary from preflight
1767663 (14dd979a). Both short tests start fresh at z = 99. They use
the original matched Group 434 ICs and stellar tables. The first uses
the monotonized central slope limiter (type 2). The second changes
only the limiter to minmod (type 1). The two integrations share the
HLLC flux, Courant factor 0.4, synchronized levels and eight MPI ranks.
The diagnostic checks particle inventories at the native sink rebuilds.
It measures rank-local negative internal energy reports in both runs.
The step counts are equal but the adaptive time grids can differ.

The effective files are under
`/gpfs/kjhan/RAR_QUMOND/runs/g434_slope_pair_W8MjlTtE/` in
`moncen/effective.nml` and `minmod/effective.nml`. Both use eight steps,
one unreachable aout of 1.1, tout of 1e100, and foutput and fbackup
of 1e9. Expected snapshot and backup storage is zero. The binary and
logs have a 4 GiB allowance. Available space was 136 TiB at staging.

Read `result.json` after checking the manifests. The completion marker
only reports that the experiment ran. An alert in minmod rules it out
as a sufficient fix here. If the control fails to reproduce the problem,
the experiment is inconclusive. Even a clean minmod log would still
require tests through the target and checks on numerical diffusion.
No production dependency or gravity-model parameter changes.

## Outcome and time step test

[Grammar 1791896](results/g434_slope_pair_1791896/result.json)
finished both eight-step runs. We verified the input, staging and
output manifests. The diagnostic returned minmod_failed. All alerts
came from level 8. The final scale factors differed by 7.61e-5 in
relative terms.

| Limiter | Reports | Lower bound on negative leaf visits | Minimum internal energy density in code units |
|---|---:|---:|---:|
| Monotonized central | 14 | 2,038 | −1.149e-12 |
| Minmod | 8 | 243 | −8.964e-13 |

A cell can appear more than once. Both global histories stay positive
while local cells fail before cooling. Changing the limiter alone
does not solve the problem. The compact archive has its own digest.
The original manifests also refer to logs and inputs on Grammar.

Grammar 1792251 started after 1791896. Runner e92fd878 keeps minmod,
HLLC, the original physics and the same executable. It halves the
Courant factor from 0.4 to 0.2 and allows 18 steps to cover the
previous interval. Remapping occurs at step zero in both tests
(nremap 20 versus 10). Compare elapsed physical expansion as well
as the actual time steps before judging the effect on the alerts.
No pressure fix or production restart was enabled.

The effective file is
`/gpfs/kjhan/RAR_QUMOND/runs/g434_courant_bKdvT9yn/trial/effective.nml`.
This test uses eight MPI ranks with 32 GiB per rank for up to three
hours. The single aout of 1.1 and tout of 1e100 are unreachable.
Both foutput and fbackup are 1e9. No snapshots or backups are due.
The allowance for logs and executable is 4 GiB, with 132 TiB free at
staging.

## Measuring the cost of the native pressure correction

The minmod run at Courant factor 0.4 produced 243 negative leaf
visits in eight steps. Grammar 1792392 repeats this run using
a4d50079. It enables pressure_fix with beta_fix = 0, so the native
dual energy method can replace total energy only if the thermal
energy inferred by subtraction is negative. The test does not change
the runs in the production queue.

We first require the linker to reproduce the executable from
1767659 byte for byte. We then add a [passive wrapper](tools/g434_dual.f90)
around set_uold. After this routine returns, unew includes the source
terms and uold includes the pressure correction. We measure both
states on owned leaves before the final gravity kick. The wrapper
checks density, momentum and the passive fields for equality. The
mask selects cells where field 18 exceeds half the gas density,
regardless of level. It traces the selected material and does not
establish membership of a future galaxy.

The [analysis](tools/g434_dual.py) checks the volume of the leaves at
every step, counts cells with nonpositive thermal energy and sums
both signed and absolute corrections in code units. The sum of
absolute corrections relative to the last thermal energy measures
their scale. It is not a conserved physical energy across epochs.
The usual diagnostic after the gravity kick runs separately.

The eight MPI ranks use 32 GiB each for at most two hours.
The effective file is
`/gpfs/kjhan/RAR_QUMOND/runs/g434_dual_EsRQsrTO/trial/effective.nml`.
One unreachable output at a = 1.1, tout = 1e100 and intervals of
1e9 for foutput and fbackup imply no snapshots or backups.
The log and executable allowance is 4 GiB with 137 TiB free.

## Repeat the comparison at the measured QUMOND epoch

The older ΛCDM run 1767882 had a positive final state despite many
negative cell updates earlier in the trajectory. We therefore test
the time history before using the snapshot. Group 434 remains an
early gas calculation. These trials cannot supply galaxy rotation
curves or establish which model fits a RAR.

[Job 1792599](results/g434_qhistory_1792599/history.json) checked
the QUMOND logs for all sixteen ranks in each of five segments. The
restart chain follows jobs 1764143, 1764313, 1764616, 1765622 and
1765639. It spans steps 0 to 195. The checkpoint manifests link each
segment to its predecessor. Each interval has a record after cooling
on each of levels 8 through 13, giving 1,170 records. No segment
logged a negative internal energy alert. The diagnostic after the
Godunov update reports only failures, so these logs do not quantify
the minimum at that stage. The endpoint has no stars or sinks.
The history audit verifies the recorded manifests and logs. The
matched job also verifies the target file against its recorded digest.

### Which gas state supplies the gravitational work?

The [passive diagnostic](tools/g434_work.f90) observes the existing
update. Let h be the old acceleration times half the step, and let
Δp = ρ₀ h be the impulse per volume. The code evaluates the change
in kinetic energy using the transported momentum p and density ρ.
The diagnostic compares (p + Δp/2) · Δp / ρ with the alternative
(p₀ + Δp/2) · h using the old momentum p₀. Both estimates use the
same transported state and the same final momentum. We check our
reconstruction of the native impulse and work against the actual
update. We count changes of sign in both directions. A single-step
estimate cannot determine the trajectory with a different source.

The [two-cell test](results/g434_work_1792551/test.log) at e667c663
reproduced the native energy and momentum exactly. On one cell the
alternative changed the internal energy density from −0.125 to
+0.875 in code units. On the second it changed +0.125 to −0.875.
These manufactured inputs test the diagnostic only.

### Conditional jobs

Grammar 1792588 uses b11a1648 and waits for 1792251. The runner
requires the 18-step test to cover the earlier eight-step interval
without a recorded alert. It then starts fresh at z = 99 with the
same minmod slopes, HLLC flux, Courant factor 0.2 and pressure_fix
off. It checks that the scale factors over the first 18 intervals
match the short trial. The wrapper leaves the hydro solver unchanged.
The input includes cooling and heating, metals, stellar sources and
AGN feedback. Dust and radiation transport are off.

The effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/g434_work_match_qYiBCYcK/trial/effective.nml`.
Eight ranks use 32 GiB per rank for at most six hours. The single
matched output has a = 0.0150190075407252 (z = 65.5823), with
tout = 1e100, foutput = fbackup = 1e9 and nstepmax = 128. The
previous output used 24,817,378,472 bytes. The budget is 64 GiB for
one output and 4 GiB for logs and executable, with 135 TiB free at
staging. No backup is scheduled. A recorded negative state prevents
release of the snapshot for the comparison.

Grammar 1792605 uses fd236236 after 1792588. It checks the two
snapshot manifests and the earlier QUMOND history. It measures
density, regional thermal and kinetic energies and a gas-only Newtonian Jeans length
relative to the mesh. This common resolution diagnostic is not a
QUMOND collapse criterion. The job writes compact tables. The two runs
differ in their initial fields, expansion histories, time steps and
slope limiters. QUMOND uses monotonized central slopes. The pair
therefore compares two numerical realizations and cannot isolate
the gravitational force law. Both jobs were pending at submission.

## Distinguishing slope reconstruction from time resolution

The QUMOND run uses monotonized central slopes. To complete the
two-by-two comparison on the Group 434 ΛCDM input, Grammar 1792657
uses 321bcb1a with the same slope setting at Courant factor 0.2.
The 18-step minmod run 1792251 differs only in slope_type. The
eight-step reference 1791896 used both slope settings at Courant
factor 0.4. All four trials start at redshift 99 with HLLC and
pressure_fix off. The number of steps and nremap change together
when the Courant factor changes. Each run remaps only at step zero.

The effective file is
`/gpfs/kjhan/RAR_QUMOND/runs/g434_courant_HaC4DhqJ/trial/effective.nml`.
The job requests eight ranks at 32 GiB each for up to three hours.
The one unreachable output has aout = 1.1 and tout = 1e100. Both
foutput and fbackup are 1e9. No snapshots or backups are due.
The 4 GiB allowance covers the executable and logs. The filesystem
had 138 TiB free at staging.

### Accounting for the thermal update

For each level and time interval we read the accepted energy change
and the positive and negative contributions to the source term. We
convert each increment to erg with its own recorded energy unit.
The residual is the accepted change minus heating plus the magnitude
of cooling. In the native cooling routine the thermal state is
bounded before adding the effective source term. The accepted
change uses the original conserved energy as its baseline. Their
difference can therefore include the effect of bounding the input
temperature and floating-point roundoff. The log does not separate
those terms by cell.

The global inventories immediately before and after level 8 cooling
provide an independent check of that level only. Finer levels have
already completed cooling. The leaf volumes across all levels must
cover the box exactly at each synchronized step. The comparison
uses the shortest total elapsed proper time since initialization.
When this cuts through a step, we weight the step by its fractional
duration and report its entire contribution as well. This is a
constant-rate interpolation within that step. The counts of thermal
alerts cover each full run because rank-local messages alone cannot
assign every event an exact time.

### Comparison at Courant factor 0.4

[Grammar 1792716](results/g434_heat_1792716/budget.json)
integrated 2.25396658 × 10¹⁴ s of proper time from z = 99. This
includes 99.706% of the last minmod interval. The source terms
below give the magnitudes of the net heating and net cooling in
cells of each sign. They do not resolve individual radiation processes.

| Slopes | Heating (erg) | Cooling (erg) | Residual (erg) | Residual / heating | Residual / cooling |
|---|---:|---:|---:|---:|---:|
| Monotonized central | 7.242 × 10⁵⁶ | 8.778 × 10⁵² | 7.740 × 10⁵² | 0.01069% | 88.17% |
| Minmod | 7.092 × 10⁵⁶ | 2.664 × 10⁵³ | 7.753 × 10⁵¹ | 0.00109% | 2.91% |

Level 8 accounts for the residual to the precision shown. At each
step the independent global energy difference and the recorded level 8
increment agree to within 6 × 10⁻¹⁴ of the gas total energy just
before this update. Heating dominates the energy exchange at this
epoch. Normalizing by the much smaller cooling contribution illustrates
the scale of the residual. Neither ratio measures the physical error
in the cooling rate. Both runs failed the earlier local sign check.

Job 1792669 lacked h5py in the default Python environment. The shared
reader uses the verified environment in 1792709 and later. The
second attempt stopped on the last digit of the scale factor. The
successful reader checks equality of the two global records and
allows a relative difference of 10⁻¹⁵ against the level record,
which reports an extra digit. Grammar 1792721 adds the shorter
minmod steps after 1792251. Job 1792722 compares all four runs
after 1792251 and 1792657. Both analyses use 1787dacf and write
only diagnostics.

### Shorter steps with minmod

[Grammar 1792251](results/g434_courant_1792251/result.json) used the
same executable and initial fields as 1791896. We reduced the Courant
factor from 0.4 to 0.2 and kept pressure correction off. Both runs
redistributed the load only at the start. The first step took 0.50527
times the original code time. The 18 steps reached a = 0.01293464,
past the eight-step endpoint at a = 0.01260485. Neither the local
pre-cooling check nor the global diagnostic reported negative internal
energy. The longer steps had produced 243 negative leaf visits on
level 8. A cell can contribute more than once. The checks cover only
the recorded stages over this short interval.

[Grammar 1792721](results/g434_heat_1792721/budget.json) compared the
same 2.25396658 × 10¹⁴ s of proper time as above. Linear weighting
included 98.890% of the sixteenth short interval. Heating contributed
6.6573 × 10⁵⁶ erg and cooling removed 4.2961 × 10⁵² erg. The recorded
increment exceeded their difference by 1.83 × 10⁴² erg, or
2.75 × 10⁻¹⁵ of the heating. The sum of absolute residuals across
levels and steps was 8.99 × 10⁴² erg. The two level 8 inventories
agreed within 4.52 × 10⁻¹⁴ of the gas energy before the update.

The energy balance now closes to near roundoff. Heating decreased
by 6.1% and cooling fell by a factor of 6.2 relative to the longer
minmod steps. We therefore cannot infer convergence of either rate.
Grammar 1792736 (49197ea7) tests 38 steps at a Courant factor of 0.1
with the same initial redistribution. After success, 1792788
(eff205e0) checks the inputs, executable and effective settings
and compares all three minmod runs over the same physical interval.
Neither job requests snapshots or backups.

### How much energy did pressure correction add?

[Grammar 1792392](results/g434_dual_1792392/result.json) completed the
eight-step minmod trial at Courant factor 0.4. Of 610,857,528 leaf
visits, 238 had nonpositive internal energy before correction. The
update raised the energy in exactly those 238 cases. No nonpositive
value remained at that stage. The counts on steps 5, 6 and 7 were
3, 41 and 194 with steps numbered from zero. All occurred on level 8.
None of the 433,267,650 visits that passed the advected material cut
needed a correction. The check after the gravity kick also found no
negative internal energy.

The sum of the absolute changes was 9.6103 × 10⁻¹⁸ in code units,
or 1.8811 × 10⁻⁶ of the final thermal energy at the measured stage.
This ratio describes the magnitude of the intervention. The 243
negative visits in 1791896 came from a different trajectory and a
later stage of the update. We cannot attribute their difference to
five specific cells. The uncorrected short-step trial remains the
basis for the matched comparison. This control alone cannot bound
the effect of pressure correction over the full zoom.

## Recompute the force at the density epoch

The [fixed-source calculation](tools/g434_resolve.py) reads the gas
and particle masses at the same expansion factor. It does not use the
stored acceleration arrays, whose time within a gravity update may
differ between integrators. We sum leaf masses on a periodic 256³ mesh
and deposit CDM by cloud in cell when present. For the 128³ calculation
we average the density over each group of eight cells before solving.
Both solves subtract the box mean. In unit-box coordinates we use
the Poisson factor 1.5 Ωₘ a and multiply by the snapshot length unit
divided by the squared time unit to obtain accelerations in m s⁻².
Each source uses its own Ωₘ. The [periodic solver](tools/qumond_remap_fft.py)
computes the Newtonian gradient, evaluates the simple QUMOND function
on faces with a₀ = 1.2 × 10⁻¹⁰ m s⁻² and zero external field, then
solves a second Poisson equation. We change the sign of the gradients
to obtain the acceleration.

[Grammar 1792903](results/g434_resolve_1792903/fields.json) read only
the QUMOND snapshot at step 195, z = 65.5823. The earlier thermal table
provided a regional gas mass cross-check. Its failed ΛCDM control was
excluded. The analytic plane wave, homogeneous source, Newtonian limit,
periodic particle assignment and equal-gas cancellation checks passed.
The zoom mask contains 15,116 parent cells. The comparison uses the
1,625 coarse cells whose eight children all lie inside the mask.
We average the finer vectors over those children. Each common cell
spans 4.3468 physical kpc and receives equal weight.

| Acceleration on the same QUMOND gas | Fine RMS (m s⁻²) | RMS after subtracting the vector mean (m s⁻²) | RMS of coarse minus fine / fine RMS |
|---|---:|---:|---:|
| Newtonian gas | 2.1751 × 10⁻¹³ | 1.4333 × 10⁻¹³ | 0.431% |
| QUMOND gas | 5.2268 × 10⁻¹² | 3.3980 × 10⁻¹² | 0.682% |
| QUMOND minus Newtonian gas | 5.0098 × 10⁻¹² | 3.2554 × 10⁻¹² | 0.693% |

The ratio of the two RMS amplitudes is about 24. The Newtonian gas
calculation omits CDM. The mesh test probes the sensitivity of a
smoothed force estimate to the resolution of the source and the
operator. It cannot validate the native AMR forces, the time evolution
or the RAR of a formed galaxy.

Grammar 1792915 depends on successful completion of 1792605 and checks
the thermal decision from 1792588. Both force jobs use f97ea580,
two CPUs, 16 GiB of RAM and a 45-minute limit with no new snapshots.
For a successful pair, let L and Q denote gas from the ΛCDM and
QUMOND snapshots and D the CDM from ΛCDM. The comparison resolves
the vector difference into two terms at each location.

- `fixed_gas` equals g_Q(L) − g_N(L + D). Both predictions use L.
  The prescription changes gravity and removes CDM.
- `changed_gas` equals g_Q(Q) − g_Q(L). This term includes differences
  in the ICs, background expansion, numerical settings and gas history.
- `endpoint_difference` equals g_Q(Q) − g_N(L + D). We check the
  vector sum before taking any RMS. The amplitudes need not add.

This decomposition depends on the choice of L as the fixed distribution.
It does not isolate a causal change of gravity during galaxy formation.

## Gas response in the two baryon-only runs

[Grammar 1792991](results/g434_history_1792991/) compared 45 archived
input fields across levels 8 to 12. The two sets have identical
digests. Both runs used the same executable and recorded 195 time
intervals of 0.085. They used different restart schedules. The audit
checked the chain of parent manifests, effective parameters and all
16 rank logs for five QUMOND segments and three Newtonian segments.
Each history contained 1,170 cooling records spanning levels 8 to 13.
Neither run reported a negative internal energy alert, a star or a sink.
The checks concern the archived inputs and logged states. They cannot
exclude an unreported transient.

[Grammar 1775005](results/g434_growth_modes_1775005/summary.json)
compared the mass inside the fixed comoving window between steps 72
and 195, from z = 85.87 to 65.58. The fractional changes relative
to each starting mass were −0.40530% in QUMOND and −0.01326% under
Newtonian gravity. The periodic box conserved the total gas mass
to the precision shown. The same comoving region can lose mass when
gas flows across its boundary.

Among 16,777,216 translations by integer parent cells, only 11,069
yielded a more negative fractional change under QUMOND. The windows
overlap. This rank describes a region selected in a separate ΛCDM
run and has no interpretation as a detection significance. On the
common scale of the mean gas mass in a window, the QUMOND minus
Newtonian change was −0.0039173. The six fundamental modes and the
mean contributed −0.0021716. The remaining modes gave −0.0017457.
Removing these long waves in analysis leaves their effects on the
nonlinear evolution in place.

### Does enhanced acceleration imply inflow?

The [initial conditions](results/g434_initial_transport_1774599/fields.json)
already give opposite signs for the two cosmologies at z = 99. In the
registered window the gas in the baryon-only input flows out on
balance. In the ΛCDM input gas flows in. The two baryon-only histories
allow us to compare subsequent growth from the same starting flow.

For each history we measure the change of gas mass from step 72 to
195 divided by the mean mass of a window. We compare the difference
between these changes with two quantities at step 72. The first is
the negative divergence of the gas momentum density divided by the
cosmic mean gas density. The second is minus the divergence of the
peculiar gravitational acceleration. Positive signs indicate net
inflow and gravitational convergence, respectively. Gravity can vary
across a volume even if its mean vanishes. A uniform acceleration
contributes nothing to the second quantity.

The [calculation](tools/g434_response.py) uses physical cell widths,
centred differences and periodic boundaries. For the coarser solve
it averages the mass and momentum before taking derivatives. Each
coarse cell contributes according to the fraction covered by the
original window. The measured gas mass change uses the same 256³
projection for both resolutions. We also subtract the mean and the
six fundamental Fourier coefficients of each scalar field before
computing the window averages. The derivative of the mass flux here
uses the step 72 snapshot. Recovering the integrated flux of the
hydrodynamic solver would require the interface fluxes at every step.

[Grammar 1793004](results/g434_response_1793004/response.json) recovered
the measured fractional changes for both histories in all 512 windows.
The 256³ projection at step 72 gave the following averages in the
target window. Rates refer to the cosmic mean mass of a window.

| Quantity | QUMOND | Newtonian gas |
|---|---:|---:|
| Gas density contrast | −0.000768 | −0.000438 |
| Rate of change from mass flux (Myr⁻¹) | −6.842 × 10⁻⁵ | −5.383 × 10⁻⁶ |
| Gravitational convergence (Myr⁻²) | −7.674 × 10⁻⁶ | −1.010 × 10⁻⁷ |

Both runs show gravitational divergence and net outflow in the
underdensity. Gravity points towards surrounding matter. The signs
are consistent with faster evacuation in QUMOND. The divergence
does not imply a repulsive interaction. Holding the Newtonian gas
map fixed and switching to QUMOND changes the convergence by
−5.656 × 10⁻⁶ Myr⁻². Changing to the evolved QUMOND density under
QUMOND contributes another −1.917 × 10⁻⁶ Myr⁻². Reversing the order
gives −7.618 × 10⁻⁸ Myr⁻² for the density term and −7.496 × 10⁻⁶
Myr⁻² for the gravity term. The partition depends on the reference
density. Both paths give the same total, −7.573 × 10⁻⁶ Myr⁻². On
the 128³ grid the total is −7.544 × 10⁻⁶ Myr⁻².

Of 511 translated windows, 509 avoid the original region. Within
these 509 the sign of the difference in convergence agrees with
the sign of the later difference in gas accumulation in 505 cases.
The difference in mass flux already gives 502 agreements. Removing
the mean and the fundamental modes gives 503 and 497, respectively.
The raw counts alone say little about the additional information
in the gravitational field.

### Spatial prediction check

[Grammar 1793032](results/g434_blocks_1793032/report.json) used
[ordinary least squares](tools/g434_blocks.py) on the 509 translations
that avoid Group 434. Each fit predicts the QUMOND minus Newtonian
difference in accumulated mass in one octant. We excluded that octant
and a strip one lattice interval wide around it, including across
periodic boundaries. We estimated the mean and scale of each input on
the training windows. Each prediction uses only earlier fields from
the two simulations and coefficients fitted outside its test region.

The baseline uses the gas density contrast and the convergence of
mass flux from each run. One extension adds the difference in
gravitational convergence from the two evolved gas distributions.
Another evaluates both gravity laws on the Newtonian gas map.
The table gives pooled prediction RMSE in units of the mean gas mass
of a window. The fold count compares the first extension with the
baseline. Both resolutions predict exactly the same mass changes.

| Grid | Modes | Gas state | Add gravity | Add gravity on fixed Newtonian gas | Octants improved by adding gravity |
|---|---|---:|---:|---:|---:|
| 128³ | All | 3.188 × 10⁻⁶ | 1.939 × 10⁻⁶ | 1.665 × 10⁻⁶ | 8/8 |
| 256³ | All | 1.498 × 10⁻⁶ | 1.493 × 10⁻⁶ | 1.596 × 10⁻⁶ | 4/8 |
| 128³ | Shorter | 3.149 × 10⁻⁶ | 1.835 × 10⁻⁶ | 1.754 × 10⁻⁶ | 8/8 |
| 256³ | Shorter | 1.491 × 10⁻⁶ | 1.451 × 10⁻⁶ | 1.603 × 10⁻⁶ | 6/8 |

On the finer mesh the baseline alone recovers 509 of 509 signs for
all modes. Adding gravity reduces the error by 0.37% over all modes
and 2.67% for the shorter modes. The large improvement at 128³
depends on the mesh. The standardised design matrices have condition
numbers as high as 7.29 × 10⁴. Individual fit coefficients therefore
give poor evidence for a physical partition. Earlier gas flows have
already responded to gravity. These tests cannot rule out that
response or establish an independent predictor of the galaxy RAR.
All windows share the same periodic realization and the same
long-wavelength environment. Additional galaxy targets need separate
initial conditions and checks on the signs of the initial flows.

## 2026-12-20 KST — Thermal rejection and a shorter timestep

[Job 1792588](results/g434_thermal_1792588/result.json) reached the
step 195 QUMOND epoch in 31 ΛCDM steps. All 76,329,730 leaf cells at
the endpoint had positive internal energy. During the run, however,
15 alerts recorded 71 nonpositive leaf visits on level 8. The minimum
energy density was −2.38 × 10⁻¹³ in code units. No such visit passed
the material mask. We excluded the snapshot and the dependent jobs
1792605 and 1792915 were cancelled. The passive estimate using the
alternative work term changed all 71 signs back to positive in a
single update. We have no trajectory with that alternative.

[Job 1792736](results/g434_thermal_1792736/result.json) completed
38 minmod steps at CFL 0.1 with no recorded alerts. Its endpoint
was a = 0.0131001163, earlier than the comparison epoch. Over the
[common interval](results/g434_heat_1792788/budget.json), reducing
CFL from 0.2 to 0.1 changed heating from 6.657 to 6.445 × 10⁵⁶ erg
and cooling from 4.296 to 1.330 × 10⁵² erg. The energy residual at
0.1 was 9.38 × 10⁻¹⁶ of the heating. The budgets close but the
integrated cooling still depends strongly on timestep. The compact
manifests in the two thermal directories verify the small archived
files. The original manifests also reference data on Grammar.

Grammar 1793781 (dc047d58, build 1792551) starts from the z = 99
initial conditions again. Only the CFL factor and the redistribution
interval (20 to 40) changed in the effective input at
`/gpfs/kjhan/RAR_QUMOND/runs/g434_work_match_L461JoC1/trial/effective.nml`.
The run checks all 38 pilot scale factors and enforces the original
thermal veto. The target is a = 0.0150190075407252. The 128-step
limit allows one HDF5 output (~23 GiB, 64 GiB check), no backups
and 4 GiB for logs. The filesystem had 126 TiB free at submission.
Jobs 1793789 and 1793790 (935d86b2) require successive successful
exits. They check the matched fields and recompute gravity on fixed
grids. Different slope limiters and initial conditions still limit
what this comparison can tell us about the gravity law.

## 2026-12-20 KST — QUMOND saved state at step 276

The request from 1780974 produced output 00006 in the run directory
for 1765640. [Grammar 1793793](results/g434_q276_1793793/summary.json)
checked the completed 15,605,397,360-byte HDF5 file against the text
metadata. At a = 0.01828420776105413 the previous step was 275 and
the source generation was 276. All 72,814,792 leaf cells had positive
internal energy. The minimum energy density was 7.292 × 10⁻¹³ in
code units. The [file digests](results/g434_q276_1793793/checkpoint.sha256)
identify this output separately from the earlier matched epoch.
This check covers the saved state only. The parent has yet to reach
a = 0.020 at this checkpoint. The independent audit (1781009) and
one-step test (1781138) remain prerequisites for recovery.

## 2026-12-20 KST — failure during update 279

Job 1765640 stopped at 15:15:43 KST before its time limit. The last
completed update was 278. During update 279, MPI rank 1 reported one
level-12 cell with internal energy density −3.174 × 10⁻¹⁴ in code units
after Godunov evolution and synchronization. The same value appeared
after cooling. The solver rejected the state. These messages locate
the first recorded failure but do not isolate the underlying mechanism.
The automatic checks 1781009 and 1781138 failed. Their downstream jobs
cannot supply a verified pair at a = 0.020.

[Audit 1794323](results/g434_q279_audit_1794323/failure.json) matched
247 source records on each of 16 ranks and checked the saved file
against the hash from 1793793. The [restart state](results/g434_q279_audit_1794323/reference.json)
at generation 276 has no stellar or sink particles. T/μ ranges from
3.47 to 101.38 K. The audit authorizes a diagnostic restart only.

Grammar job 1794328 (a1786854) uses
`/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_half_p6G6pWrj/effective.nml`.
The test halves the timestep cap from 0.085 to 0.0425. It requests
eight updates from step 276 with the same executable, physics and
mesh rules. The final two updates must cover the original failed
interval from −53.1314181093044 to −53.0464181093044 in code time.
A shorter adaptive step would prevent this comparison. The test also
checks the restart clock, gravitational field, source generations,
gas and particle masses, cooling coverage and signs of invalid cells.

The job requests 16 MPI ranks and 20 GiB per CPU for at most 8 hours.
The only scheduled output (noutput=1) lies beyond the test at aout=1.1
and tout=1e100. Both periodic intervals are 10⁹ steps. A dump would
cost about 15.6 GB. The test requires zero new dumps and backups,
with a 4 GiB allowance for diagnostics and 126 TiB free at staging.
Even a clean test would establish neither timestep convergence nor a
production endpoint. No comparison job depends on it.

## 2026-12-20 KST — locating the first nonpositive state

In the coupled QUMOND path, the label `godunov+sync` covers more
than one operation. The code applies the fluxes, exchanges boundary
updates and calls `set_uold`. This routine applies the first gravity
kick. The synchronized QUMOND solve supplies the second kick later.
The original message therefore cannot distinguish a loss of positive
internal energy during transport from a loss during the first kick.

The [passive diagnostic](tools/g434_qwork.f90) reads the old state,
the state just before `set_uold` and the state on return. For every
occupied level on each rank it counts nonpositive leaves at all three
stages. It records the cell with the lowest internal energy density
before the kick, including its position, tracer fraction and all three
conserved states. It also records the minimum and cell index after the
kick. For this cell the native momentum impulse is the old density
times half the step times the acceleration. The expected energy change
uses the midpoint momentum divided by the transported density. A
second estimate uses the old momentum and density. Neither estimate
writes to the evolving fields. A positive alternative estimate would
only describe this update on the original trajectory.

The first build (1794348) failed due to local names that collided with
imported symbols. [Build 1794350](results/g434_qwork_1794350/test.log)
relinked the original executable byte for byte before adding the
wrapper. Two test cells gave one negative state before and after the
kick. For that cell the internal energy densities were 2, −0.125 and
−0.125 in code units. The passive estimate was +0.875. Both cells
had the expected final momenta and energies. These are manufactured
data, not measurements in Group 434.

Job 1794357 (7bbf4588) uses `/gpfs/kjhan/RAR_QUMOND/runs/g434_qwork_CnHthPSQ/effective.nml`.
It restarts from the same generation 276 as 1794328 and uses the
original cap of 0.085 for four updates on 16 ranks (20 GiB per CPU,
5 hours). It uses the same dummy schedule as the eight-update run.
No new dumps or backups are requested (15.6 GB per dump, 4 GiB for
diagnostics, 125 TiB free). The job preserves a nonzero exit if the
solver refuses the state. The marker `DIAGNOSTIC_ONLY` requires
agreement with the reported rank, level, step, density, velocities
and thermal minimum. Even a match does not prove the identity of the
cell in the original log, which lacks coordinates. A missing marker
requires inspection of the rank logs and any `observed.json`.

The replay runs on three nodes and the short-step test runs on one.
The comparison uses the last three completed epochs before the failed
interval. It reports differences in leaf count, gas mass, tracer,
momentum, total gas energy, expansion factor and rms force. These
measures cannot exclude local differences in the AMR hierarchy. The
replay also tests the combined effects of restart, instrumentation
and MPI placement. None of these comparisons provides a validated
snapshot for the ΛCDM–QUMOND comparison at a = 0.020.

[Job 1794365](results/g434_qepochs_1794365/epochs.json) checked the
original data and rejected a deliberate shift of 0.0425 in code time.
The number of leaves rose from 72,824,669 to 72,843,177 over these
three epochs. Job 1794371 (fa59ac9b) waits for both simulations with
`afterany:1794357:1794328` because an abort may provide diagnostic
information. It requires the full three-epoch prefix from both runs.

## Where Group 434 first loses positive thermal energy

The replay (1794357) reproduced the negative internal energy at step
279, level 12, on RAMSES rank 2. It stopped at the positivity check.
The archived parent log identifies the rank, level, density, velocity
and energy to printed precision. Only the replay records the cell
number and position. That distinction limits the comparison.

The original job script also counted `output_policy.txt` as a dump.
Its postprocessing therefore stopped before checking the 16 rank logs.
The same pattern occurs in the submitted half-step script. New versions
use `dump_policy.txt`. The check still rejects any unexpected output
or backup. The separate [analysis 1794919](results/g434_recheck_1794919/)
verified the inputs, checkpoint, MPI placement and all logs in a new
directory. The failed application and its files remain unchanged.
Job 1794921 waits for 1794328 with afterany and checks the full eight
updates separately from the three-epoch comparison (1794371). Neither
postprocessor can turn a partial evolution into a successful restart.

### Four consecutive updates of one leaf

The [history](results/g434_local_1794924/history.csv) tracks the
minimum on this rank and level. Cell 6128182 remained at the same
coordinates and supplied both minima at each update. Internal energy
densities here use code units of 10⁻¹³.

| Step | Before transport | After transport | After first gravity kick | Initial Mach number |
|---|---:|---:|---:|---:|
| 276 | 7.29205 | 5.34452 | 5.34452 | 7.52 |
| 277 | 5.34831 | 3.42705 | 3.42705 | 8.81 |
| 278 | 3.43080 | 1.53809 | 1.53809 | 11.04 |
| 279 | 1.54179 | −0.31737 | −0.31737 | 16.53 |

[At the last update](results/g434_recheck_1794919/balance.json)
transport reduced total energy density by 8.348 × 10⁻¹³ and kinetic
energy density by 6.489 × 10⁻¹³. Their difference exceeded the available
internal energy by 20.58%. The deficit exceeds nine trillion floating
point spacings of the total energy. The first kick changed internal
energy by only 3.23 × 10⁻²⁷. The passive alternative also gives a
negative value. The hydro predictor itself includes gravity.

[Analysis 1794924](results/g434_local_1794924/mesh.json) found the
same initial state at zero-based level-12 index (1920, 2036, 1914)
in output 00006. All 343 cells in the surrounding cube were at
level 12. The [six face neighbours](results/g434_local_1794924/faces.csv)
each had a positive outward velocity difference relative to the
central cell. Three regrids followed the checkpoint. The cube
establishes the initial geometry only.

### Local replay of the first flux update

[Grammar 1794928](results/g434_flux_1794928/flux.txt) relinked the
original executable and checked it byte for byte. We replaced only the
main program for the local test. The driver calls the linked MUSCL
routine with the 18 conserved fields and three gravity components in
the 6³ stencil from step 276. With the original predictor and HLLC,
the largest relative error among density, momentum components and
total energy after transport was 1.44 × 10⁻¹⁶.

Each row below uses the same starting state. Entries are the loss of
internal energy density per unit code time in units of 10⁻¹². Negative
values mean that the gas gains thermal energy.

| Reconstruction | Δt = 0.085 | Δt = 0.0053125 | Δt = 0.085, predictor gravity off |
|---|---:|---:|---:|
| Monotonized central | 2.29121 | 2.24049 | 2.21750 |
| Minmod | 1.76485 | 1.72334 | 1.70674 |
| Piecewise constant | −0.48075 | −0.47695 | −0.47647 |

At half the original step the first rate was 2.26407. Shortening
the step reduces the loss per update but has little effect on the
initial rate. Minmod reduces that rate by about 23% at fixed step.
Piecewise constant reconstruction changes its sign and can introduce
numerical heating. Only the first flux calculation is reproduced here.
The shorter trials cover shorter physical intervals. No trial in this
table predicts a stable integration through step 279.

### Test over the full failed interval

Grammar 1794932 (81c9cd69) starts from checkpoint 276 with the original
executable and Δt capped at 0.085. Only `slope_type` changes from 2
to 1 relative to the replay namelist. The run uses HLLC, adaptive
levels 8–13, QUMOND, cooling and heating, metal enrichment and stellar
and AGN source modules. The initial checkpoint has no stars or sinks.
Dust and radiation transport are off. The run must complete four updates
through the same time as the eight steps in the half-step test.

The effective namelist is
`/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_minmod_SlWRncMP/effective.nml`
with SHA-256 `69573b8398808eafb2ff0189cbc0d987934b553a51a8f05844210b19215397a4`.
The job requests 16 ranks with 20 GiB per CPU and a five-hour limit.
The dummy schedule has noutput = 1, aout = 1.1, tout = 10¹⁰⁰ and
foutput = fbackup = 10⁹. It requests no dump or backup. Each dump
would cost about 15.6 GB. The diagnostic allowance is 4 GiB with
118 TiB available at staging. The test cannot supply a science
snapshot or establish convergence.

### The velocity gradient limit in a region of expanding gas

[Grammar 1794939](results/g434_cold_1794939/response.csv) applied the
linked CPU MUSCL routine to the level-12 region around the failed
cell at step 276. We examined a 32³ cube and required all cells of
each 6³ stencil to be available at level 12. This left 2,208 of
4,096 octs, or 17,664 cells. We checked the net balance of each oct.
The two copies of each of 24,056 shared cell faces agreed exactly
in mass, momentum and energy flux for every method and both steps.
This comparison excludes interfaces with coarser or finer cells.

The first two methods use HLLC. The next two use the local
Lax–Friedrichs flux (LLF). The last method uses minmod for the
scalar fields and caps the velocity change across a cell at the local
sound speed. The parser admits type 9 only with LLF in the supported
CPU ideal gas configuration. We used the native gravity predictor.
The table shows fractional changes in internal energy density across
transport alone. The last column sums over all included cells at
the original step before forming the fractional change.

| Method | Target, Δt = 0.085 | Target, Δt = 0.0425 | Region, Δt = 0.085 |
|---|---:|---:|---:|
| HLLC, monotonized central | −26.71% | −13.20% | −0.362% |
| HLLC, minmod | −20.57% | −10.16% | −0.347% |
| LLF, minmod | −21.91% | −10.81% | −0.343% |
| LLF, sound speed limit | +9.20% | +4.58% | −0.313% |

Only the sound speed limit reverses the local sign among these
methods. Relative to LLF with minmod, the change in the velocity
increment has 17.1% of the norm of that increment, or 0.0076% of
the norm of the initial velocity. Every method left all sampled
cells positive on this first update. The original method failed
three updates later. The local rise in energy calls for a check
of numerical heating before adopting the limiter for longer runs.
Transport through the fixed volume can also change the local energy.

### Fixed position during the restart

The [original replay](results/g434_thermal_1794952/cell.csv) measured
the same cell at the beginning of four successive updates. Temperature
divided by the mean molecular weight fell from 3.466 K through 2.569
and 1.666 K to 0.757 K. Peculiar speed rose from 1.641 to 1.687 km/s.
These conversions use the nominal comoving box size 25 h⁻¹ Mpc and
the scale factor at the start of each step. Across transport the ratio
of final to initial P/ρ^(5/3) fell from 0.753 to 0.658 and 0.461.
The last update gives a negative internal energy, so we leave the
last ratio undefined. A fixed cell samples moving gas. The ratios
alone cannot measure entropy production in a gas parcel.

[Build 1794943](results/g434_track_1794943/) verified the original
executable by relinking it before adding a read-only probe to
`set_uold`. Two test cells checked the reported states and the native
momentum and energy updates. The probe follows level-12 coordinates
(1920, 2036, 1914) even when the location of the minimum changes.
A missing or duplicated location fails the check.

Grammar 1794949 (4edf200b) runs the LLF calculation with the sound speed
limit from the same checkpoint. Its namelist differs from the minmod
control 1794932 only in the Riemann solver and slope setting.
The path is `/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_sonic_98w2xlzz/effective.nml`.
The SHA-256 is `656661a17ecaa1623b33988aeb8df51c7ada2cb59af7316c7761aefe4928891a`.
The four steps have a cap of 0.085 with 16 MPI ranks, 20 GiB per CPU
and a five-hour limit. With noutput = 1, aout = 1.1, tout = 10¹⁰⁰,
foutput = fbackup = 10⁹, we require zero new dumps and backups.
A dump would use about 15.6 GB. We allowed 4 GiB for logs and had
117 TiB available. The application log confirms the chosen limiter
and restart at step 276. No output from this diagnostic can serve as
a galaxy snapshot.

Job 1794955 (cc49c8f3) depends on successful completion of 1794949.
It compares the four starting states at the same coordinates and the
global inventories after the first three completed steps. The LLF
trial changes both flux and slope settings relative to the original
trajectory. Only the local single-update comparison separates their
effects. The outcome of the time evolution is pending.

## Matched epoch after the ΛCDM time step reduction

[Grammar 1793781](results/g434_work_match_1793781/) reached the
expansion factor of QUMOND step 195 with 62 ΛCDM updates. The
shorter time step eliminated the nonpositive energy reports in
this interval. [1793789](results/g434_work_pair_1793789/thermal.json)
and [1793790](results/g434_resolve_1793790/fields.json) completed
the comparison of the gas and the reconstructed accelerations.
[1795033](results/g434_align_1795033/) found close alignment of QUMOND
with the ΛCDM acceleration when both use the ΛCDM gas distribution.
Using the gas evolved with QUMOND gives a negative cosine in this
region. Most translations of the region have a positive cosine.
The matched epoch precedes the failure at update 279. These results
do not validate a continuation through that failure.

## The shorter time step also failed in the fourth interval

Grammar 1794328 completed seven of eight updates starting at step
276 with Δt = 0.0425. The last interval began at code time
−53.0889181093044. The [diagnostics](results/g434_qepochs_1794371/half_failure.txt)
report one negative internal energy density on level 12 after
transport and synchronization. Its value was −1.991 × 10⁻¹⁴, also
reported at cooling. Publication stopped. The full-run check 1794921
rejected the logs. [The source digests](results/g434_qepochs_1794371/half_sources.sha256)
refer to the original files. No snapshot from this restart enters an
analysis. Halving the step alone did not solve the problem.

[Grammar 1794371](results/g434_qepochs_1794371/epochs.json) compared
the three preceding matched epochs. The last corresponds to original
step 278 and shorter step 281 at code time −53.1314181093044.
The fractional changes in total gas energy and rms force were
−4.94 × 10⁻⁷ and +2.94 × 10⁻⁷. There were 21 fewer leaves.
These small global differences did not predict the subsequent local
loss of positivity. The minimum alone cannot establish that the same
cell failed in both runs. This comparison is independent of the
fixed-mesh z ≃ 9 calculation.

## Can gas advection explain the thermal change at step 276?

[Grammar 1795317](results/g434_advect_1795317/transport.csv) used
the original CPU flux routine with the same gravity predictor, mesh
and 17,664 leaves as [1794939](results/g434_cold_1794939/). We tagged
gas in a scratch copy with K = e/ρ^(5/3), its logarithm and a spatial
constant. Here e is internal energy per unit volume. The passive
quantities were advected with the same method and time step as the gas.
The control scalar stayed constant. In a separate call without the
new labels we obtained identical fluxes of mass, momentum and energy
on every cell face used in the comparison. The full table of original
gas updates also matched byte for byte.

For each cell, e₀(ρ₁/ρ₀)^(5/3) gives the contribution from an adiabatic
density change at fixed K. Replacing the initial K with its advected
value gives the passive prediction eₚ. The first three columns after
the method below give changes as percentages of e₀. They sum to the
total change during transport. The last column counts cells where
|e₁/eₚ − 1| exceeds 1%. The step is 0.085.

| Method | Density change alone | Advection of K | Remaining change | Total | Count |
| --- | ---: | ---: | ---: | ---: | ---: |
| HLLC, monotonized central | −2.62 | 0.00 | −24.09 | −26.71 | 50 |
| HLLC, minmod | −2.48 | 0.00 | −18.09 | −20.57 | 20 |
| LLF, minmod | −2.94 | +0.32 | −19.29 | −21.91 | 18 |
| LLF, sound speed limit | −2.52 | +0.33 | +11.39 | +9.20 | 246 |

At the failing site, the sound speed limit gives 11.65% more energy
than the passive prediction. Transporting log K gives 11.78% more.
HLLC with minmod gives 18.55% less with either label. Halving the
time step leaves differences of +5.73% and −9.02%, respectively,
over half the interval. For the full step the corresponding regional
differences are only +0.026% and −0.0076%. Global energy totals
can conceal large local differences.

The passive calculation tests an adiabatic prediction using the
numerical mass transport. It cannot measure physical entropy generation
in shocks or distinguish every numerical contribution to the difference.
The result applies to the first transport update before source kicks
and cooling. No passive label entered the evolving simulation.

## Following the HLLC solution beyond the original failure

[Grammar 1794932](results/g434_q279_minmod_1794932/summary.json)
completed all four updates with minmod, reaching a = 0.01847235637
at step 280 with 72,850,947 leaves. The original solver failed
during the last of those updates. The test wrote no new snapshot
or backup. The archived manifests also cover the full logs and
checkpoint in the run directory specified in dump_policy.txt.

Grammar 1795339 uses revision 32b5f924 and
`/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_follow_wB3Cd9fk/effective.nml`
(SHA-256 a4c7f30dce2e3503e1c47952278d7fab845c1007bc51857e9470f7baec66669c).
Only nstepmax changes from 280 to 288. The read-only probe from
1794943 now measures the original cell under HLLC with minmod.
It must reproduce the local first update, match the previous
four-step endpoint in scale factor, leaf count and global gas
energy, and report all twelve updates for a successful comparison.
We restart from 276 because neither short test wrote an endpoint.
The calculation requests 16 MPI ranks at 20 GiB per rank for up to
10 hours, with the same 0.085 step cap. Stellar and AGN modules
are enabled but the starting state contains no stars or sinks.
Cooling, heating and enrichment are enabled. Dust and radiation
transport are off. The schedule has noutput = 1, aout = 1.1,
tout = 10¹⁰⁰ and foutput = fbackup = 10⁹. It allows zero new
snapshots and backups. The previous dump used 15.6 GB. The allowance
for logs is 4 GiB and free space was 120 TiB at staging.

## A smooth expansion with known cell averages

[Grammar 1795351](results/g434_expand_1795351/expansion.csv) tested
the same native flux routine against a smooth solution of the ideal
gas equations. We set density and thermal energy to the starting
values in the failing cell. We averaged the two measured outward
velocity increments along each axis to prescribe three positive
diagonal gradients Hᵢ. We imposed no transverse gradient, density or
pressure variation, gravity, cooling or expansion of the cosmological
background. The flow itself expands. One case starts at rest at the
centre. The other has the original bulk velocity there.

For initial velocity Vᵢ + Hᵢxᵢ the exact solution at time t divides
each velocity component by sᵢ = 1 + Hᵢt at fixed position. The density
falls as 1/J, where J is the product of the three stretch factors.
The thermal energy density falls as J^(−5/3). Uniform pressure in
space gives zero acceleration along each trajectory. The kinetic
energy from velocity variation inside a cubic cell is

    e_var = ρ Σᵢ (Hᵢ Δx / sᵢ)² / 24.

We added this contribution to the initial cell average of total
energy. At the endpoint we subtracted the exact contribution before
comparing the inferred thermal energy to the exact heat content.
A separate two-point Gauss rule along each axis checked the total
energy integral. These definitions compare errors in the conserved
cell averages after removing the motion of the cell mean.

Refinement by a factor f divides Δx and Δt by f. The code takes
one step at fixed Δt/Δx. Its dimensionless inputs change through
the velocity increments and their kinetic energy. The rows with
f = 0 instead check a uniform flow. Each row covers just one step,
so errors at different f refer to different elapsed times.

### Equal elapsed time

[Grammar 1795359](results/g434_exact_1795359/fixed.csv) then evolved
the same solution through 0.085 code time units in all cases. Each
update discards a two-cell layer on every side after evaluating
the full 6³ stencil for each surviving oct. This prevents boundary
conditions from affecting the central cell. We checked positivity
throughout the shrinking volume and reproduced the single-step
thermal errors with the separate driver. The table gives the signed
error as a percentage of the exact thermal energy at the centre,
using the measured bulk velocity.

| Cell width | Updates | HLLC, monotonized central | HLLC, minmod | LLF, minmod | LLF, sound speed limit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Δx | 1 | −21.44 | −21.44 | −21.40 | +26.07 |
| Δx | 8 | −20.94 | −20.94 | −20.93 | +26.01 |
| Δx/2 | 2 | −5.29 | −5.29 | −5.30 | +13.78 |
| Δx/4 | 4 | −1.32 | −1.32 | −1.32 | +6.96 |
| Δx/8 | 8 | −0.33 | −0.33 | −0.33 | +2.57 |

The two HLLC slope choices give nearly identical results on a linear
velocity profile. At the original spacing, the exact kinetic energy
of variation within a cell is 12.88 times the initial thermal energy.
This contribution falls quadratically with cell width. Splitting the
time step at fixed cell width changes the error little. At the finest
spacing the sound speed limit gives +0.49% for zero initial velocity
at the centre and +2.57% for the measured bulk velocity. HLLC with
minmod gives −0.33% in both cases to the precision shown.

The test specifies the physical thermal energy before adding the
kinetic variance to the conserved input. The actual AMR checkpoint
only supplies conserved averages. The experiment therefore does not
recover an unmeasured velocity distribution inside its cells.
The observed diagonal gradients motivate a resolution test of expanding
gas in the zoom. The experiment neither proves convergence of the zoom
nor justifies changing its energy or selecting a solver by positivity
alone.

## Refining the saved gas state at a fixed physical location

We next used the actual checkpoint from Group 434 at step 276.
The calculation reads the 18 gas fields and three gravity components
from the saved level-12 mesh around cell (1920, 2036, 1914). It
checks the six neighbouring cells and the target against the
earlier replay. The linked interpolation routine with interpol_var
and interpol_type both zero must copy every parent state exactly
to all eight children. We repeated this constant interpolation
to subdivide the stencil by factors of 2, 4 and 8 in each direction.
Only factor 2 is within the current zoom's level cap of 13.
The higher factors use local arrays in the test driver.

Each experiment covers 0.085 in code time with as many updates as
the linear subdivision factor. Every update discards two layers of
cells on each face. At the end the volume matches the original
single cell. We test transport alone and transport with the initial
gravitational field held fixed. The latter includes the force predictor
and the two momentum kicks with the original and transported densities.
We do not update the gravitational field, run cooling, change the
mesh during the integration or impose boundary values.

[Grammar 1795390](results/g434_children_1795390/transport.csv)
reproduced the step 276 internal energy and density changes for
all four methods before subdivision. The table shows changes in
the volume mean of thermal energy density, in percent of its
initial value, with the stored field. A positive value means an
increase. These are changes from the checkpoint, not errors against
the analytic flow above.

| Method | Original cell | 2³ cells | 4³ cells | 8³ cells |
| --- | ---: | ---: | ---: | ---: |
| HLLC, monotonized central | −26.71 | +5.62 | +5.62 | +5.60 |
| HLLC, minmod | −20.57 | +5.62 | +5.63 | +5.62 |
| LLF, minmod | −21.91 | +13.73 | +13.68 | +13.56 |
| LLF, sound speed limit | +9.20 | +13.73 | +13.68 | +13.56 |

Each method with minmod also changes sign when gravity is off.
Thermal energy averaged over the 8³ cells differs from the value
inferred after averaging conserved variables by less than 0.08%
of the initial thermal energy. We verified this difference against
the density-weighted kinetic energy of motions relative to the
mean flow. For mass, each momentum component and total energy, we
checked the change against the integrated flux across the parent
boundary plus the kicks. All normalized residuals were below 2 × 10⁻¹⁶.

Constant interpolation inserts no new information inside the parent.
Its sharp jumps at the original faces remain as the mesh becomes
finer. The agreement of the finer mean values within a solver family
does not establish physical convergence. With HLLC and minmod the
largest internal energy density reaches 1.11 times the
initial value with 2³ cells and 1.44 times with 8³ cells. The
difference between HLLC and LLF persists at the finest spacing.

## Checking the interpolation before evolving the children

The original test job 1795401 stopped at link time because the
driver and refine_utils.o both defined the child limiter. The
replacement [1795408](results/g434_children_1795408/refinement.csv)
uses the existing object. It also reproduces the full constant
interpolation table from 1795390 byte for byte.

We tested all 125 parents in the central 5³ cube using six face
neighbours from the surrounding 7³ cube. Conservative minmod
interpolation alone gives nonpositive internal energy in 358 of
1000 children. These come from 94 distinct parents, including five
invalid children in the target oct. The existing QUMOND child
limiter reduces the momentum and energy slopes in those 94 parents.
It preserves child densities and passive variables. All children then
have positive internal energy. The largest change in total energy
averaged over an oct is below 6 × 10⁻¹⁵ of the corresponding initial
thermal energy. The target requires a limiter coefficient of 1/64.
Its least energetic child has 38.16% of the parent's original
internal energy density. In contrast, minmod interpolation of
primitive variables produces positive states but adds total energy
equal to 8.00 times the initial thermal energy at the target.

[Two local updates](results/g434_children_1795408/limited.csv) with
the limited conservative interpolation stay positive in all eight
test cases. With the stored force, the mean target thermal energy
increases by 5.92% with HLLC and minmod, and 13.34% with LLF and
minmod. This confirms that the choice of flux matters even with
conservative positive child states. The production settings were
unchanged. This local exercise does not test coarse-fine boundaries
or the cost of refining a large volume.

## Recovering the sound speed comparison from the completed physics steps

Grammar 1794949 reached its synchronized endpoint but the Slurm job
failed in the tracking script. The application logged five starts
(276 through 280) and four ends (276 through 279). The original
check expected exactly four starts. Job 1794955 was cancelled
because of this dependency.

[Grammar 1795417](results/g434_retrack_1795417/) verified the
original job, inputs and log checksums in a fresh directory.
It repeated the cooling and field checks and reproduced both
summary.json and recovery.json byte for byte. The extra start must
have the requested stopping step, the final leaf count and the
same clock as the last completed update. No transport or tracked
state at step 280 is allowed. We did not change the failed job's
files or rerun the simulation.

The LLF trial reached the same scale factor 0.01847235637 as the
HLLC trial with minmod. They finished with 72,851,927 and 72,850,947
leaves respectively, both with zero stars and sinks. Gas mass agreed
to the reported precision of about 10⁻¹⁴ in code units. The difference
in total gas energy was about 9.2 × 10⁻⁹ of the HLLC value. Similar
global inventories do not imply the same internal energy in a cold
cell. Neither run saved a new checkpoint.

[Grammar 1795421](results/g434_thermal_1795421/cell.csv) replaced
the cancelled comparison. This table uses the scale factor at the
start of each update to convert the original gas state. The raw
tracker instead records the scale factor at the transport stage.
The values below are T/μ in K at a fixed comoving position.

| Update | HLLC, monotonized central | LLF, sound speed limit |
| --- | ---: | ---: |
| 276 | 3.466 | 3.466 |
| 277 | 2.569 | 3.825 |
| 278 | 1.666 | 4.200 |
| 279 | 0.757 | 4.592 |

At the start of update 279 the density differed by 0.167% and the
velocity vectors by 0.0272 km/s. The temperature proxy differed
by a factor of 6.07. The original HLLC calculation then lost
positivity. In the LLF trial the ratio of final to initial K across
transport was 1.120, 1.115, 1.110 and 1.106. The initial passive
comparison above rules out advection of K as a sufficient explanation
for the first increase in this numerical experiment. We cannot
identify all four increases with physical heating. This comparison
changes the flux and slope together. The HLLC minmod test at the
same location is separate.

The 12-step HLLC continuation 1795339 was already running with
the earlier tracker. Grammar 1795424 depends on its unsuccessful
exit. Recovery requires the specific start-count assertion, an
application completion record and both prior summaries. It cannot
admit an early stop caused by a physical or numerical failure.

## Local refinement at fixed transport settings

The failed level-12 cell already existed when the gas lost internal
energy. A limiter applied at child creation does not act on that
existing cell during transport. The offline test on 125 parents
therefore cannot establish recovery in the evolving zoom.

[Grammar 1795463](results/g434_patch_1795463/test.log) reproduced the
original executable byte for byte before relinking two diagnostic
wrappers. The fixture checked existing flags, repeated marking,
partial overlap and a disjoint oct. The observer resolved the eight
distinct level-13 children. Only the diagnostic executable changes the
flag map. It adds a cube of five level-12 cells on a side, centred at
zero-based index (1920, 2036, 1914), after native flagging and before
coarser nesting. It exchanges flags across ranks. No production
refinement threshold or gravity equation changes.

Grammar 1795469 uses b552c0e9 and the same namelist as 1794932 at
`/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_patch_h8jv7AnT/effective.nml`.
The restart reads output 00006, at step 276. The HLLC flux, minmod
slopes, constant interpolation to new children, timestep cap 0.085
and all sources stay fixed. No child limiter is enabled. The first
update must reproduce the earlier transport. The first regrid must
add 875 leaves relative to the unmodified run. Three subsequent
updates sample the same comoving volume at twice the linear
resolution. We measure the mean of the eight thermal energy densities
and the kinetic energy of the relative motions separately. Treating
all energy above the bulk kinetic energy as heat would mix the two.

The job requests 16 ranks with 20 GiB each for up to six hours. It
writes no new checkpoint or backup. The local intervention tests
sensitivity to resolution with minmod. It does not test the original
monotonized central slopes, establish convergence, or justify using
a fixed patch for galaxy formation. The result is pending.

## Vary resolution at the original HLLC slope

The unmodified run used the monotonized central slope (MC). The
earlier local refinement test uses minmod. We need both slopes on
the locally refined mesh to separate a slope change from a change
in resolution.

Grammar 1795701 uses c0b91383 and the binary from 1795463.
The effective input at
`/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_patchmc_Jl2GXHBx/effective.nml`
has SHA-256 6ec50f76390b62db81666777779f7fe68ee378fd40174b0f221504bf490ed1b2.
We compared the file with both earlier namelists. Relative to the
original 1765640 only the restart number, stopping step and output
schedule change. Relative to 1795469 only slope_type changes from
1 to 2. Both local tests impose the same 125 flags after the first
transport. The reference for that first MC transport is the
[unrefined MC calculation](results/g434_cold_1794939/response.csv).
The first regrid must add 875 leaves to the original 72,824,669.
The final clock and total gas mass can be compared with minmod.
There is no valid unrefined MC final state at step 280.

The job requests 16 MPI ranks with 20 GiB each for six hours.
The restart uses the existing 15.6 GB checkpoint at step 276.
The four updates use a cap of 0.085, noutput = 1, aout = 1.1,
tout = 10¹⁰⁰ and foutput = fbackup = 10⁹. We expect zero new
dumps or backups and allow 4 GiB for logs. Available space at
staging was 111 TiB. The calculation uses the original cooling,
enrichment, stellar and AGN settings. Dust and radiation transport
remain off. The imposed refinement is a local diagnostic and
cannot serve as an adaptive rule for production.

## Transport at the failing location with minmod

[Grammar 1795710](results/g434_transported_1795710/cell.csv) measured
the first four transport stages of the active HLLC/minmod replay
1795339. The extraction checked all 16 ranks against the leaf counts
in 1794932 and verified that the records were unchanged after
analysis. Both the first transported internal energy and the initial
state agree with the earlier independent measurements. The location
is the same level-12 cell in all four updates. The temperature proxy
uses the scale factor at the start of each update.

| Update | Initial T/μ (K) | Internal energy after transport (code units) | K after / K before |
| --- | ---: | ---: | ---: |
| 276 | 3.466 | 5.792 × 10⁻¹³ | 0.815 |
| 277 | 2.782 | 4.302 × 10⁻¹³ | 0.761 |
| 278 | 2.088 | 2.820 × 10⁻¹³ | 0.672 |
| 279 | 1.383 | 1.346 × 10⁻¹³ | 0.489 |

The fixed cell reached the lowest internal energy density in the
volume after each transport step. The subsequent gravity impulse
changed the global minimum by less than 3 × 10⁻¹⁴ of its value.
At step 279 the initial gas density was 0.238% higher than in the
failed MC calculation. The initial T/μ values were 0.757 K with MC
and 1.383 K with minmod. The drop in K = P/ρ^(5/3) at a fixed
position can include advection. Minmod preserves positivity through
these four transport stages but the minimum continues to fall. No
claim of a successful 12-step continuation follows from this extract.

## Can a local change of face flux preserve the cold gas?

We tested the stored state at step 276 with the original MC slopes
and HLLC flux. A second call to the existing CPU routine uses the
LLF flux with the sound speed limit on the velocity slopes. The
[diagnostic driver](tools/g434_exchange.patch) saves signed transfers
for all 18 conserved and advected variables before adding any
passive test labels. The check compares the native update with the
sum over the six faces. Each interior face must give equal and
opposite increments in its two adjacent cells.

The trials use a diagnostic K = e / ρ^(5/3), where e denotes
internal energy per unit volume. We compare K after transport with
the minimum initial K in the cell and its six face neighbours.
If the ratio is below a specified threshold, we substitute the
second flux on all shared faces adjacent to that cell. We apply the
same flux to both cells, then recompute the test from the original
state and the current set of faces. A face can switch only once.
The iteration ends when no additional interior face changes.
The outer flux remains HLLC in every mixed case. Pure LLF uses
its own outer flux.

This experiment tests one possible conservative response to low
internal energy. The thresholds are numerical probes. The LLF
calculation carries no guarantee of satisfying a local bound on K.
The diagnostic reports violations left after the iteration, including
those away from the boundary. It cannot enforce an entropy inequality
for the evolving AMR calculation. No change enters the zoom solver.

Grammar 1795796 reproduced the earlier transport table byte for byte.
Among 17,664 cells and 50,552 shared faces, only the target fell below
90, 95 or 99 per cent of the initial local minimum at either time step.
All states were positive. The original K ratios were 0.75261 and
0.87958 for dt = 0.085 and 0.0425. Replacing the six adjacent fluxes
raised these ratios to 1.12021 and 1.05907. The internal energy density
then increased by 9.20 and 4.58 per cent. With a strict minimum at the
full step, 19,904 faces changed and 3,459 cells still fell below the
minimum, including 2,052 interior cells. The residual in each of the
18 component budgets was below 4e-19 relative to the sum of absolute
states and fluxes after accounting for the outer flux.

The next test uses a single pass. Each cell below a chosen threshold
requests a fraction of LLF9 on all six faces. Bisection seeks the
initial local minimum of K if pure LLF9 reaches it. Otherwise the
cell requests pure LLF9. Each interior face takes the larger request.
The test measures remaining violations after this adjustment. Matching
the target K by construction cannot establish accuracy. An independent
adiabatic expansion test measures thermal error against the exact
solution after subtracting the analytic kinetic energy of unresolved
motion. It checks both unmixed limits against job 1795351.

Grammar 1795819 reproduced the exchange table exactly. The LLF9
fractions on the six faces were 0.67219 and 0.67048. The ratios
of final to initial internal energy density were 0.97452 and
0.98725. All three triggers selected only the target. The largest
relative budget residual was below 4e-19.

The expansion test shows why this is insufficient. With a trigger
of 0.99 at the original resolution, the central thermal error in
the static frame went from -21.47 to +1.88 per cent at the full
step. At the half step the trigger did not fire and the error
remained -10.61 per cent. In the moving frame, three cells on
the outer boundary still violated the 0.99 threshold at the full
step. The centre had an error of +1.91 per cent. At four times
the linear resolution, the unmixed full-step error was about
-0.33 per cent in either frame. A fixed fractional threshold
depends on the time step. This result does not justify adopting
that threshold in the AMR code.

### Minmod follow-up at step 280

Grammar 1795339 failed during the requested 12-step run from
checkpoint 276. The level-12 cell at (1920, 2036, 1914) changed
from 1.34990e-13 to -1.18662e-14 in internal energy density
during transport. The value was already negative before the
gravity kick. The rank 1 log excerpt in results/g434_follow_1795339
records this failure. Minmod delayed the failure by one update.
The conditional log check 1795424 stopped because the aborted run
lacked its completion summaries. Neither job supplies a valid
trajectory. The local refinement trials remain separate tests.

## Locating strongly expanding gas without specifying a position

[Grammar 1795849](results/g434_risk_1795849/) read checkpoints
195 and 276. For each axis we took the smaller of the two one-sided
increments in the normal peculiar velocity, setting negative results
to zero. The increments use the same orientation on both sides of
a cell. We divided ρ times the sum of their squares by 24 times the
internal energy density. For uniform gas with a diagonal linear
expansion the numerator divided by 24 gives the kinetic energy of
relative motion inside a cell. The saved averages cannot resolve
this energy separately. We use the ratio to locate strong gradients
in cold gas. It has no explicit time step dependence.

Both runs through the data reproduced the independent leaf counts,
box volume and minimum internal energy. We excluded cells without
six leaf neighbours at the same level from the gradient estimate.
The sign of a diagonal derivative depends on the coordinate axes.

| QUMOND step | Level 12 leaves | Complete neighbourhoods | Ratio above 1 | Maximum ratio |
| --- | ---: | ---: | ---: | ---: |
| 195 | 54,186,424 | 53,372,438 | 0 | 0.1151 |
| 276 | 54,973,584 | 54,151,489 | 18 | 10.6187 |

At both epochs the maximum on level 12 occurred in the same cell
that later failed. It also had the smallest internal energy density
in the box. At step 276 all 18 candidates expanded along all three
axes. The base mesh had 22 additional candidates, two of which
expanded along all three axes. This diagnostic was designed after
the failure. It cannot establish a prospective failure rate or
accuracy at a coarse-fine boundary.

### The same comoving cells at z = 65.58

[Grammar 1795871](results/g434_meshpair_1795871/comparison.json)
matched ΛCDM step 62 with QUMOND step 195 at a = 0.01501900754.
Of 56,611,148 complete level-12 neighbourhoods in ΛCDM and
53,372,438 in QUMOND, 53,372,430 coincided. We matched integer
parent coordinates and the index within each oct. The cell width
was 136 physical pc. Each model supplies its own gas mass weights.
The divergence uses centred differences of peculiar velocity. It
excludes the homogeneous Hubble flow.

The fraction of the gas mass at positive divergence was 43.47%
in ΛCDM and 100% in QUMOND. Of the common cells, 25,797,048 had
positive divergence in both models. In the other 27,575,382 cells
only QUMOND had positive divergence. Every common QUMOND cell had
positive increments on both faces along each of the three axes.
The corresponding ΛCDM count was 8,109,126. The average expansion
score was 0.001577 in ΛCDM and 0.00002492 in QUMOND. The fraction
with positive divergence does not measure the strength of a
velocity gradient relative to the thermal energy.

At the later QUMOND epoch, the [buffer count](results/g434_meshpair_1795871/buffers_276.csv)
included the two layers of neighbours used by the transport stencil.
The union of 18 cubes of side five contained 322 distinct existing
leaves at level 12. Splitting each once would add 2,254 leaves
before any additional nesting or redistribution. A threshold of
0.25 would pick 161 centres and 1,111 existing leaves in their
buffers. Six more positions lack a level-12 oct in that case.
The estimate excludes the work to provide those positions.

The matched volume is selected by the Group 434 zoom and by
the availability of neighbours. This selection favours a particular
environment. Its millions of cells are correlated samples of a
single realization. In particular, a local increase in the divergence
of the peculiar velocity need not imply a net loss of gas mass from
the larger window. The latter depends on the flux of mass through
its surface. The two models differ in their initial baryon fields
as well as in their gravitational dynamics. We therefore also use
the identical baryon initial conditions verified in 1792991.

### The sign and magnitude of the velocity divergence

[Grammar 1795898](results/g434_meshctrl_1795898/comparison.json)
compared the two baryon-only runs at step 195. All 53,372,438
complete neighbourhoods at level 12 coincided. To check indexing,
we sampled every 4,093rd complete cell in each file. For these
13,040 cells we addressed the neighbours by Cartesian coordinates
and took the difference between opposite faces' neighbouring
velocities directly. The signs on all three axes agreed in every
case. The absolute tolerance on the difference in the summed
increments was 1e-18 in code units with relative tolerance 1e-10.

Both baryon-only calculations had positive divergence in every
common cell. The volume mean of Δx ∇·v was 3.77729e-9 in the
Newtonian control and 1.97135e-7 in QUMOND, in code units. Their
ratio is 52.2. The two runs share the same length and velocity
units. The ratio compares volume means at one time. It is neither
a force ratio nor a growth factor. The ratio uses a small positive
denominator. At this site, the direction of expansion alone cannot
distinguish the two gravity laws. The ΛCDM comparison also changes
the matter content and the initial perturbations.

Group 434 samples an expanding underdensity in both baryon-only
runs. Use it for the thermal and mesh tests. A matched phase does
not ensure that both models form a galaxy there. The RAR comparison
requires a collapsed descendant in each run and a resolved rotation
curve. These high-redshift measurements do not satisfy either
requirement.

## What changes when the target volume is refined?

The minmod run 1795469 reached the step-280 boundary. Its original
checker compared transport before the regrid with cooling after it.
At step 276 the former has no level-13 leaves. The latter has 1,000.
Splitting 125 cells into eight adds 875 leaves relative to the
unpatched run. The transport at step 277 sees those 1,000 leaves.

Audit 1796063 reproduced the old assertion on the saved logs. It
checked the leaf totals on each side of each regrid and the counts
at levels 8 through 13 between cooling and the next transport.
Moving one update from level 12 to 13 preserved the total but failed
the corrected check. Two earlier attempts (1796038 and 1796053)
lacked imports in the negative test. No evolution was repeated.

The table gives thermal energy density after transport in code units.
The reference is 1795710. The refined values average the eight
children of the same comoving cell from step 277 onward.

| Step | Original | Refined |
| --- | ---: | ---: |
| 276 | 5.79192e-13 | 5.79192e-13 |
| 277 | 4.30233e-13 | 6.20292e-13 |
| 278 | 2.82017e-13 | 6.61358e-13 |
| 279 | 1.34622e-13 | 7.02301e-13 |

At step 279, restricting conserved quantities first would give
7.14620e-13 because it also counts velocity variance. Even after
excluding this contribution the thermal means differ by a factor
of 5.22. This sensitivity rules out treating the thermal evolution during transport
as independent of resolution. The test stops before the unrefined
minmod failure at update 280 and does not establish convergence.

Audit 1796072 depends on an unsuccessful exit from 1795701. It
requires completed evolution and the original assertion failure
for the MC test. It cannot certify an aborted simulation.

## Selecting the refined region from gas motion

The fixed cube tested a cell that was known to fail. For a second
test we score every level-12 leaf with six unrefined neighbours on
the same level, including neighbours owned by other ranks. We use the
input to transport, while it is still available in uold. We take the
smaller of the two positive outward increments of each normal velocity
component, or zero when either increment is negative. We flag centres
when ρ Σ (Δv)² / (24 e) exceeds one, where e is the internal energy
density. The rule uses neither the failed position nor its temperature
as a threshold. It was designed after inspecting this failure.

Each of the 16 ranks shares its centres before the next regrid. We add
two layers on each side, account for periodicity and count each cell
only once. The first regrid follows transport at 276. Each later step
can add centres. During this short trial we keep the union to avoid
immediately removing a patch when its children exclude it from the
next census. The test stops if more than 128 centres are needed.
Incomplete stencils do not initiate refinement. The procedure cannot
correct a failure on the first transport or at the highest level.

The first build 1796091 failed on the Intel MPI import. A shell
quoting error was also corrected. Grammar 1796094 rebuilt the
reference executable byte for byte before linking the wrappers.
Manufactured states checked the two face orientations, compression,
missing or refined neighbours, overlapping flags and periodic edges.
They did not test communication in a distributed mesh.

Grammar 1796111 recovered the original four-step result byte for byte
and rejected a missing sample. It reproduced the independent
checkpoint census, peak scores and target state. The [18 centres](results/g434_exp_read_1796111/centers_276.csv)
occupy a single region. They are not 18 independent sites. The maximum
of 10.618685 is at the site that failed during unrefined transport.

Grammar 1796115 uses 844c184a and
`/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_expansion_zhyAOKBn/effective.nml`
(SHA-256 fe8362c7d625d92e6b3ae43cd22b7ede3abc1e98f2781889cba1ba28032d52d2).
Relative to 1795469 only nstepmax in the namelist changes, from 280
to 284. The diagnostic binary selects the patches at run time.
The original hydro, enrichment, stellar and AGN prescriptions remain
in force. Dust and radiative transfer are off. The shared allocation
requests 16 MPI ranks at 20 GiB per rank for eight hours. Output
00006 is a read-only input (15,605,397,360 bytes). The schedule
has noutput=1, aout=1.1, tout=1e100, foutput=fbackup=10⁹. No dump
or backup is due. Allow 4 GiB for the run including logs, with
112 TiB free at staging.

At 276 the new run must reproduce all 18 coordinates and scores,
54,151,489 complete neighbourhoods and 322 flags. The excess over
the minmod regrid should be 2,254 leaves. Later counts may change.
All eight updates must pass the checks on gravity, thermal energy,
time, mesh inventory and sources. Even a pass would test only short
term stability, not convergence, galaxy formation or the RAR.

## Fixed refinement with the original MC slopes

Grammar 1795701 completed the four transport steps. Its original
postprocessor failed the obsolete equality between the level-13
transport and cooling counts at 276. [Audit 1796072](results/g434_patch_audit_1796072/)
reproduced the assertion and passed the staggered inventory checks.
It rejected the deliberate transfer of one update from level 12
to level 13. We used the original logs throughout.

At 276 the target had internal energy density 5.34452e-13 after
transport. After refinement the eight children averaged 5.74712e-13,
6.14224e-13 and 6.52718e-13 for steps 277 through 279. Their minimum
at 279 was 5.33682e-13. The refined MC run crossed the failed
interval and reached step 280 at the same time and reported gas mass
(1.00000002426081) as refined minmod. The final inventories differ
by 77 leaves (72,851,899 and 72,851,822). The value 952 in patch.json
compares MC to *unrefined* minmod. The two refined runs agree on
positivity here but give different thermal energies. The fixed cube
used the known failure location and only three updates used its
children. This cannot validate longer evolution or adaptive selection.

## Eight updates with the adaptive expansion criterion

Grammar 1796115 completed the MPI evolution from 276 through 283, but
the batch exited with status 1 at the predicted first leaf excess.
[Audit 1797421](results/g434_patch_audit_1797421/) reproduced that
assertion using the original logs. The first audit attempt 1797412
expected only active levels in the mesh printout. The log includes
the complete tree down to level 1. We now check levels 1–8 for full
coverage before comparing leaf counts at levels 8–13. The run directory,
original status and logs are unchanged. No rerun or new dump was needed.

The initial meshes agree. At the first regrid the [logged number of
grids](results/g434_patch_audit_1797421/patch.json) differs from unpatched
minmod by 0, 2, 3, 8, 6 and 322 on levels 8 through 13 respectively.
The predicted 2,254 extra leaves describe only the level 13 contribution.
The 19 additional grids on the coarser levels account for another
133 leaves, giving 2,387 in total. The logs establish this count but
do not locate the 19 grids. We cannot attribute each one to a specific
neighbour rule without their coordinates.

The [revised check](tools/g434_patch.py) verifies the octree identity
at every step against a separate diagnostic. Eight times the number
of grids at level L minus the grid count at L+1 must equal the cooling
count at L after the regrid. Each following transport must use these
same counts. Moving one update from level 12 to 13 while preserving
the total [fails the check](results/g434_patch_audit_1797421/rejected.err).
The original safety checks on all sixteen rank logs passed. The
[summary](results/g434_patch_audit_1797421/summary.json) and
[thermal audit](results/g434_patch_audit_1797421/recovery.json)
were reproduced byte for byte from the archived logs.

All 18 centres and their scores agree with the independent census.
There were 322 marked parents on every step and no additional centre.
The minimum internal energy density of the eight tracked children
after transport at 283 was 5.785 × 10⁻¹³ in code units. At step 284
the scale factor reached 0.01866339, gas mass was 1.00000002426079,
and there were 72,881,439 leaves. The diagnostic crossed the previous
failure interval. Seven updates used the refined cells. We have no
saved endpoint, no long-term convergence test and no evidence yet for
the criterion at a second independent site.
