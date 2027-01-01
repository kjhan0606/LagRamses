# FDM integration on the RAR branch

The RAR branch imports the tested FDM changes from source revisions `ced3a0a`, `26cc037`, and `f96f291`. The ordinary AMR cycle advances the wave with particle tracking disabled. With particle tracking enabled, the wave update still follows particle–gravity synchronization. The serial FFT uses normalized mesh coordinates to assign FFT indices and uses the physical box scale in the kinetic cell width. Invalid mappings fail explicitly. The current code limits multi-rank FFT evolution to unit code boxes.

Both changed Fortran files compiled in an isolated FFTW-enabled Intel MPI CPU build of the RAR branch. The imported FDM solver file matches revision `f96f291` byte for byte. The following simulation evidence was produced on the original FDM test branches.

| Archived Grammar check | Result |
| --- | --- |
| 1267359 | In the one-rank 32³ synthetic wave, reconstructing the discrete drift–kick–drift matched the maximum complex amplitude to 2.17 × 10⁻¹⁹ in the unit box and 1.11 × 10⁻¹⁵ for code box length 25. |
| 1267467 | The multi-rank non-unit-box fixture terminated with MPI status 2 and wrote no snapshots. |
| 1267732 | For the 32³ unit-box synthetic density wave, the largest one-rank versus two-rank complex-wave difference at the final output was 2.86 × 10⁻¹³. The small grid exercised the gather and all-reduce route. |
| 1269402 | At the same saved expansion factor the phase-aligned complex RMS difference on halving the timestep was 0.0232 on the 32³ grid and 0.0231 on the 64³ grid. The spatial and temporal convergence of a galaxy calculation remains open. |

The completed diagnostics remain in `/gpfs/kjhan/RAR_QUMOND/analysis/fdm_fft_afterphi_1267359`, `/gpfs/kjhan/RAR_QUMOND/runs/fmg_1267467`, `/gpfs/kjhan/RAR_QUMOND/analysis/fdm_density_wave_mpi_1267732`, and `/gpfs/kjhan/RAR_QUMOND/analysis/fdm_n64_compare_1269402`. The integrated revision still requires a scheduled wave evolution replay. An FDM RAR calculation also requires model-specific transfer functions, a declared FDM mass and abundance, and verified force and phase convergence with the chosen baryonic model.

## Velocity transfer through phase initialization

The [serial and distributed initialization](../patch/lagRamses/fdm_step.f90) first rescales each GRAFIC velocity component to the code velocity. The FFT then solves for a scalar potential using a centred divergence and a seven-point Laplacian. Both paths set the phase to the velocity potential divided by the effective code Planck constant. The GRAFIC velocity rescaling already supplies the code convention. The implementation applies no separate scale-factor multiplier when writing the phase.

A weak-phase mode provides a direct test of velocity recovery independent of galaxy dynamics. Let \(q_i=k_i\Delta x\) on a uniform periodic grid. In Fourier space the centred divergence uses \(i\sin q_i/\Delta x\) and the Laplacian has eigenvalue \(-4\sum_i\sin^2(q_i/2)/\Delta x^2\). Reconstructing the code velocity as the centred phase gradient times the code Planck constant gives the response
\[
R_{ij}(\mathbf q)=
\frac{\sin q_i\,\sin q_j}{4\sum_\ell\sin^2(q_\ell/2)}.
\]
This describes the phase-gradient diagnostic in the small-phase linear limit. The bulk velocity mode is absent from the periodic potential. The response to an oblique longitudinal input can include a component transverse to the continuum wavevector because the direction of the discrete derivative differs from the continuum direction.

For axis-aligned longitudinal velocity modes the amplitude fraction is \(\cos^2(q/2)\). A mode at half the axis Nyquist wavenumber spans four cells per wavelength. The recovered velocity amplitude is one half and the recovered longitudinal velocity power is one quarter of the input. At one quarter of Nyquist the power fraction is approximately 0.729. At three quarters it is approximately 0.0214. The exact axis Nyquist mode has zero centred divergence. A fine-grid FDM initial condition therefore needs a signed velocity and phase audit on the resolved bands. A comparison of density power alone cannot establish matched velocities between FDM and CDM. These fractions describe the stated discretization and do not measure the physical suppression in an FDM cosmological transfer table.

The [response calculator](tools/fdm_phase_velocity_response.py) evaluates a supplied dimensionless wavevector. The regression checks the axis limits and reproduces the oblique-mode response using a separate real-space finite-difference divergence, FFT Laplacian inversion, and finite-difference gradient. A native nonzero-velocity GRAFIC replay on the RAR branch remains necessary to measure IO, unit conversion, and phase reconstruction together. The FDM jobs under the separate assembly-time project do not supply that evidence.

### Signed initial phase readback

The [GRAFIC phase verifier](../tests/check_fdm_grafic_phase.py) reads the native binary density and three velocity files and joins them to the wave stored on a uniform HDF5 mesh at coarse step zero. The verifier checks the starting epoch and the conversion between the GRAFIC box and the snapshot velocity unit. It computes the signed phase from the discrete inverse Laplacian and compares the saved complex wave to the reconstructed wave after removing one constant phase. The wave density is compared to \((1-\Omega_b/\Omega_m)(1+\delta_c)\) for the matched-start two-fluid fixture. The comparison uses raw GRAFIC velocities in km/s and the recorded length and time units to compute the code velocity and effective \(\hbar/m\). The axion mass is specified in eV.

```sh
python tests/check_fdm_grafic_phase.py RUN_DIRECTORY 1e-22
```

Provide the input files under RUN_DIRECTORY/ic and the unevolved HDF5 output under RUN_DIRECTORY/output_00001. The synthetic fixture uses two Cartesian velocity modes with opposite signs and a separate density mode. The verifier recovers the analytic signed phase and rejects complex conjugation of the saved wave even though conjugation leaves wave density unchanged. The older Grammar rank-parity bundle 1267726 retains suitable nonzero-velocity inputs and step-zero outputs. The parity results alone do not establish the signed phase and absolute normalization because the two implementations can share a conversion error. The earlier Syntax reader job 449541 stopped on the missing legacy ic_delta file before reporting any phase. Neither record is a replay of the current RAR revision.

The [Grammar phase run](tools/fdm_grafic_phase.sbatch) prepares a \(32^3\) periodic box at \(z=19\) with uniform gas and wave density. The [input generator](../tests/prepare_fdm_grafic_phase.py) writes both the legacy and separate baryon/CDM density records. The dark velocity field contains a box-scale \(x\) mode and an opposite-signed \(z\) mode with four cells per wavelength. Their expected signed longitudinal amplitude fractions are approximately 0.9904 and 0.5. The verifier reconstructs the centred velocity from the complex phase differences and reports the signed and quadrature Fourier amplitudes relative to the input for each mode. The synthetic test checks the GRAFIC ordering and requires the expected complex response from the native snapshot layout.

The staged job pins the CPU executable from Grammar 1607453 and records the separate analysis revision. It uses one CPU, 4 GiB and at most ten minutes. One HDF5 output at the starting scale factor is necessary to read the initialized wave. The archived comparable output is about 8 MB. The job checks an upper cap of 32 MiB and requires 1 GiB free. The periodic output and backup clocks are suppressed. The verifier checks that the saved state has coarse step zero. This run tests input loading and phase initialization on the archived RAR executable. It does not establish convergence of FDM zoom evolution or provide cosmological axion transfer functions. The run awaits submission.

The same signed-phase checker can report Fourier shells with `--velocity-bands`. It sums three-component velocity power over the periodic grid, excluding the zero mode, and reports the signed cross-amplitude of input and recovered velocities. Shell radii are in units of the axis Nyquist wavenumber. The comparison gives three powers per shell for the input GRAFIC velocity, the velocity reconstructed from saved complex phase jumps, and the velocity derived from the predicted centred phase gradient. This distinguishes loss from the discrete stencil from an implementation or unit-conversion discrepancy. The tables retain raw powers even in shells with at most \(10^{-12}\) of total input power, where ratios are omitted. In the synthetic axis-mode fixture the band at half the axis Nyquist wavenumber retains 0.25 of the input power and 0.50 of its in-phase amplitude. The audit applies to an unevolved uniform mesh and checks the numerical transfer of an already supplied velocity field. Physical FDM density and velocity transfers and halo-scale force convergence require their own calculations.

### Distinguishing gas and wave mass at initialization

The optional second argument `--mixed` to the phase job adds a gas cosine
with two periods along y and a dark sine with three periods along x.
The legacy density file holds the mass-weighted contrast. The separate
files supply distinct contrasts, so substituting the legacy field or
using the gas fallback for the wave changes the expected spatial pattern.
The velocity modes and output schedule stay unchanged.

At the matching start epoch the verifier compares the conserved gas
density in `hydro/level_5/uold_1` with the baryon fraction times one plus
the gas contrast. It checks the squared wave amplitude against the
complementary mass fraction times one plus the dark contrast. It reports
both means and the norm of the summed density error divided by the norm
of the expected density fluctuation about its mean. A synthetic test
permutes gas cells while preserving total mass and requires rejection.

In [rho_fine](../patch/lagRamses/rho_fine.kjhan.f90) the wave branch adds
both squared components to the existing source. The HJM fluid branch
instead adds the nonnegative real density. Particle deposition precedes
this addition when enabled. The fixture disables particles and HJM.
The initial dump in [amr_step](../patch/lagRamses/amr_step.jaehyun.f90)
precedes that step's source assembly. Summing the two saved fields tests
the input to gravity only. A subsequent force test must measure the
signed response to each density mode after the Poisson solve. The mixed
fixture has only been tested with synthetic data.

### First force on a periodic mesh

The optional `--force` argument includes the mixed initialization and
adds a second dump through `foutput=1` at coarse step one. The first
dump is scheduled at a=0.05 and the unused second scale factor is 1.1.
The two dumps should occupy about 16 MiB together. Each HDF5 file is
checked against 32 MiB. The ordinary and `--mixed` paths retain their
single initial output.

The [force check](../tests/check_fdm_first_force.py) pairs the initial
gas and wave fields with the potential and acceleration retained at the
next output. This pairing assumes the uniform step retains the force
computed before the wave update. The checker rejects inconsistent step
numbers, geometry or epochs. Each source separately enters the periodic
seven-point Poisson inversion with prefactor 1.5 Ωm a at the initial
epoch. The fourth-order negative gradient gives two independent force
templates. Their joint least-squares coefficients must each agree with
unity within 1e-7. The full force and the potential after removing its
constant mode must also have relative L2 errors below 1e-7. These are
numerical consistency tolerances for a double precision uniform grid.

The [analytic fixture](../tests/test_fdm_first_force.py) uses discrete
sine and cosine eigenmodes. It rejects a missing gas force, a doubled or
reversed wave force and a missing potential. A failure in a native run
requires checking the stored field epoch before inferring a mass error.
This diagnostic cannot establish wave evolution or galaxy convergence.

### Synchronizing the uniform wave with the gas clock

In the archived solver a7edc4a the wave drift–kick–drift reads dtnew
before newdt_fine copies it to dtold and selects the next interval.
Fresh initialization sets dtnew to zero. A force match at the second
dump can therefore coincide with a wave still at the first epoch.
The uniform non-PIC wave path now advances once after the CFL choice.
The potential remains the pre-drift solution. The previous ordering
is retained for PIC, HJM and multilevel runs. Children may revise
their parent's interval. The fix does not establish AMR synchronization,
second-order self-gravity or continuity with old lagged restarts.

The [wave checker](../tests/check_fdm_wave_step.py) reads both HDF5
clocks and tests two hypotheses using the first saved wave and the
second saved potential. For a trial interval d in supercomoving units,
each half drift multiplies the complex Fourier field by
exp(i hbar_code d L/4) with L = −4 Σ sin²(π j/N)/dx². The kick multiplies
by exp(−i d phi/hbar_code). Compare the result to the final wave after
removing one constant phase. Use the elapsed interval and the previous
interval separately. Require relative mass drift below 1e-10 and a
wave error below both 1e-7 of the norm and 1e-4 of the predicted change.
A negligible signal or two matching clocks is inconclusive. Only an
unambiguous elapsed-time match passes. A previous-interval match retains
wave_step.json and fails the job. The archived binary has not yet been
tested with this check.

For a new isolated build on Grammar, use the following after approval.

    sbatch --mem=8G --time=01:00:00 provenance/tools/fdm_grafic_phase.sbatch FULL_REVISION --rebuild-force

This uses one CPU and the same two dumps as --force. Reserve 2 GiB
for the checkout, build and diagnostics. The effective namelist is
/gpfs/kjhan/RAR_QUMOND/runs/fdm_grafic_phase_JOBID/effective.nml.
The [synthetic checks](../tests/test_fdm_wave_step.py) use an analytic
free mode at changing intervals and a nonuniform potential kick in a
miniature HDF5 pair. Native variable-step, output-clipped and restart
tests remain open.

### Fixed-source rotation curves from FDM outputs

Pass `--fdm` to [the cutout reader](tools/rar_zoom_source.py) with
the numbered HDF5 snapshot, output JSON, centre, disc normal, major
axis, target level, mesh and physical radii. Keep the adjacent
`dm_run_provenance_NNNNN.txt` generated by lagRamses. The reader checks
the epoch, simulation time, coarse step, particle switch and dark
component. Check the source and executable hashes against the original
run record separately. The field names alone cannot distinguish the
wave and Hamilton–Jacobi representations.

For each populated AMR level, integrate only leaves. Below the HJM
transition, read density directly and reject negative values. The
second field is phase. At wave levels, form the sum of squares before
averaging onto the analysis mesh. Squaring an averaged complex field
would lose mass through phase cancellation. Gas, stars and physical
sinks enter the baryon grid. The pure FDM branch rejects CDM particles.
The QUMOND solve uses the baryons alone, while the Newtonian FDM
prediction uses baryons plus the reconstructed wave or fluid density.

The output field `fdm` denotes total gravitational acceleration.
Circular speeds use the median inward acceleration on each ring.
The log residual subtracts the empirical RAR at the same baryonic
median. Nonpositive medians invalidate the corresponding logarithm.
The analysis uses periodic cutouts and imposes no external field.
It does not use the saved pre-drift potential. Recomputing gravity
cannot synchronize a lagged wave with evolved gas. In particular,
mixed-level, HJM and particle runs still need independent clock checks.
The [synthetic cases](../tests/test_rar_zoom_source.py) exercise both
storage conventions and the separation of the two source grids.
No evolved FDM galaxy is measured here.

### Checking subcycled FDM and gas intervals

Set `RAR_FDM_CLOCK=1` for a nonstatic FDM hydro run. Rank one emits a
record after each returning Godunov call. Each recursive invocation
retains the global start time, the interval supplied to fdm_step, the
new CFL interval after the parent cap and the interval supplied to
Godunov after child recursion. The record also includes the global end
time, coarse step, level, subcycle index, number of child calls and
whether the level uses HJM. This diagnostic leaves solver order intact.

Use the [clock checker](../tests/check_fdm_clock.py) on a completed log.

    python tests/check_fdm_clock.py run.log --levelmin 5 --steps 1

For a continuation supply the initial coarse step with `--start`.
Count completed coarse steps only. The driver can terminate inside
update_time before returning to Godunov. The checker reconstructs the
tree in postorder, requires child intervals to tile the parent and
checks the simulation clock t in code units at the deepest active
level. A per-call FDM versus gas discrepancy above relative tolerance
1e-13 fails the test even when the accumulated intervals agree. The
level totals apply only to intervals when that level was active.

The rebuilt uniform force fixture runs this check alongside the
independent endpoint wave replay. The archived binary predates the
diagnostic. The driver log measures the requested intervals. It cannot
establish that each solver applied them internally, that coarse-fine
fluxes match, that MPI ranks agree or that the kick potential is
time-centred. The [fabricated trees](../tests/test_fdm_clock.py) cover
unequal child intervals, changing refinement depth, lag cancellation
and incomplete records. Native multilevel clock validation remains open.

### Does the evolved wave source the next gravity solve?

After the one-step check and separate approval, the uniform CPU runner
accepts `FULL_REVISION --refresh FULL_BUILD_JOB EXECUTABLE_SHA256` with
one CPU, 8 GiB and a one-hour limit. It verifies a clean CPU build
against the source tree, module list, compiler, build options and
supplied binary hash. The one-step rebuild uses the older hydro kernel
and needs a compatible AMR parameter module.

The refresh run uses the same 32 cubed mixed source fixture at z=19
with no particles, star formation, cooling, sinks, dust or radiation.
The initial output is scheduled at a=0.05. The second scheduled entry
a=1.1 is unreachable, both tout entries are 1e100, foutput=1 and
fbackup=1000000000. Two periodic outputs give three snapshots including
the initial one, estimated at 8 MiB each or 24 MiB total. The HDF5
limit is 32 MiB per file. Reserve 2 GiB including checkout and logs.
The effective settings are recorded at
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_grafic_phase_JOBID/effective.nml`.

The [joint checker](../tests/check_fdm_refresh.py) ties the two driver
records to all three snapshot times and replays both wave advances.
If consecutive intervals are exactly equal, the second update can
verify the wave but cannot distinguish lag by timestep length alone.
The first update must distinguish the clocks. For the second potential
and force it uses the gas and wave stored after step one. Two controls
substitute the initial gas or initial wave density separately at the
same scale factor. Each substitution must change the force by more
than twice the 1e-7 relative L2 allowance, with the stale force outside
that allowance. Otherwise the source comparison remains inconclusive.
The synthetic tests cover a wrong gas source, a wrong wave source,
unchanged gas and a shifted driver log. This tests temporal reuse
of densities on a uniform mesh. A successful replay would still leave
the accuracy of the time-centred potential and AMR coupling open.

### Matched initial phases for gas and wave velocities

The optional `--coherent` argument to the Grammar phase runner selects
a separate synthetic initialization. The existing mixed and force
fixtures retain zero gas velocity. The coherent case uses one initial
dump at a=0.05, noutput=1, tout=1e100 and foutput=fbackup=1000000000.
Expected storage is 8 MiB with a 32 MiB file cap and 1 GiB free-space
requirement. The effective namelist stays at
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_grafic_phase_JOBID/effective.nml`.

Both species share the phase of each Fourier mode. For mode angle
k.x plus the listed offset, the density contrast multiplies cosine
and the longitudinal peculiar velocity in km/s multiplies sine.

| Integer mode | Offset (rad) | Gas density | Wave density | Gas velocity | Wave velocity |
| --- | ---: | ---: | ---: | ---: | ---: |
| (1,0,0) | 0.3 | 0.04 | 0.05 | −0.0006 | −0.001 |
| (0,0,8) | −0.7 | −0.01 | −0.025 | 0.0005 | 0.002 |

Divide all three saved gas momenta by the saved gas density before
converting to km/s. Compare each cell with the corresponding baryon
GRAFIC input. Recover the wave velocity from signed phase differences.
Compare four complex Fourier amplitudes per mode to the analytical
inputs including the centred wave velocity response. The gas to wave
input velocity ratios are 0.6 and 0.25. For the four-cell wavelength
the expected measured ratio is 0.5 because the centred derivative
retains half the wave velocity. The density ratios are 0.8 and 0.4.

The [synthetic readback](../tests/test_fdm_grafic_phase.py) constructs
the wave from the analytic mode potentials, verifies both ratios and
rejects reversal of the gas z momentum at fixed density and power.
No native execution of the coherent case has been verified. The two
prescribed modes do not provide cosmological transfer functions.

### Signed lagCAMB input diagnostic

lagCAMB 3b14e83335e1a7aa01c2b76f9a581f8a60e966b8 exports signed_z{99,49,19}.npz
for the pure FDM branch of the linear transfer check. Require COMPLETE
and verify artifacts.sha256 before using any real table. The exporter
multiplies transfer columns by q² once (flat geometry, q in inverse Mpc).
[prepare_fdm_signed.py](../tests/prepare_fdm_signed.py) takes a fresh run
directory and one table. The two cosine modes use the phase offsets
above, interpolating signed dimensionless values linearly in ln k.
For each species the velocity sine coefficient is −aH V/k in km/s
per unit curvature amplitude. One common scale sets the peak input
coefficient to 0.001 km/s. The GRAFIC c fields represent FDM only.
The total density uses the 0.022 and 0.12 physical density weights.

The fixture tests signs, units and relative amplitudes only. Synchronous
densities and Newtonian velocities are restricted to subhorizon modes.
The flat matter plus Lambda header omits the radiation term in the
lagCAMB expansion rate. No primordial power normalization, gauge
conversion or evolution consistency is claimed. Do not pair with the
older 67.36 km/s/Mpc namelist or hard-coded coherent readback amplitudes.
A native test needs a matching H0=67 header, scale factor, cosmology,
output policy and readback against signed_modes.json. Only synthetic
Python round trips have been checked.

### Native signed readback path

The [phase runner](tools/fdm_grafic_phase.sbatch) now accepts
`RAR_REV --signed TRANSFER_JOB REDSHIFT CAMB_REV`.
Use a completed lagCAMB transfer job and one redshift per allocation.
The runner verifies the producer revision, completion and checksums,
copies the selected table and checks the copy against the source digest.
The GRAFIC header sets H0, matter, baryon and Lambda densities, and the
initial scale factor of the effective namelist. An explicit initial dump
at the stored single-precision scale factor provides the unevolved
HDF5 fields. The schedule requests one dump (estimate 8 MiB, file cap
32 MiB), no backups, nstepmax zero and periodic intervals of one billion.
The first reported step is outside the readback comparison.

The [auditor](../tests/check_fdm_grafic_phase.py) checks the two nonzero
signed density and velocity coefficients for each fluid against
signed_modes.json. The expected wave velocity includes the discrete
phase response. The gas momentum check retains the original velocity
unit conversion. Both tests use the common GRAFIC header. A small
density perturbation can fail the contrast precision check even when
the density including the mean looks accurate. Investigate any such
failure before interpreting amplitudes.

Synthetic HDF5 tests exercise opposite signs between species and reject
both a changed transfer sign in the manifest and a reversed gas momentum
in the snapshot. Schedule tests cover redshifts 99, 49 and 19.
No native lagCAMB to lagRamses result follows from the synthetic tests.

### Oblique signed mode

The signed Slurm runner now invokes the generator with `--oblique`.
The two original axis modes remain in the input. A third mode has
integer wavevector (2, −3, 6), norm 7 and phase offset 0.45 radians.
The generator samples the signed transfer at 7 times the fundamental
wavenumber and divides each longitudinal velocity among x, y and z
in the ratio 2 : −3 : 6. The shared normalization uses the largest
absolute longitudinal coefficient across all selected modes and
both species. The two-mode generator remains available for replay.

For a unit vector n along the mode, the recovered velocity vector
should be R n in units of the signed input amplitude. On the 32³ grid
the parallel projection nᵀR n is 0.7529794 and the transverse norm
|R n − n(nᵀR n)| is 0.0679495. The transverse term measures the
stencil response relative to the continuum direction. The audit
compares all three complex components for each species before
reporting the ratio of longitudinal projections. The synthetic test
constructs the oblique potential using the discrete eigenvalues,
checks the negative y component and rejects a changed mode direction.
The extra mode leaves the box, epoch, and one-dump policy unchanged.
A scheduled native test with a verified transfer table remains open.

### Initial mass flux of the periodic wave

The centred phase gradient measures a velocity. The initial density
derivative uses a different operator. On the uniform FFT grid the
kinetic phase in patch/lagRamses/fdm_step.f90 corresponds to the
seven-point Laplacian. In code time, for a link from j to j+e,

    J_e(j) = hbar_code Im[conj(psi_j) psi_(j+e)] / dx
    d delta_j/dt = -sum_e [J_e(j) - J_e(j-e)] / (dx mean(|psi|²)).

A real potential rotates the phase without an instantaneous density
change. Summation over the periodic domain cancels every link. The
coherent and signed audits check the summed rate and record the
complex mode response divided by the input continuum rate
−|k| v exp(i offset), with v the signed sine coefficient in code units.

Linearization around a uniform wave replaces the imaginary link
product divided by the mean density with the phase difference.
Require unwrapped neighbouring differences smaller than pi in
magnitude. The kinetic Laplacian then cancels the Poisson inverse
in the phase initializer. Only the centred divergence remains.
For longitudinal input with q = k dx the signed rate fraction is
(q dot sin(q))/(q dot q). An axial wavelength of four cells gives
2/pi for the rate and 1/2 for the centred velocity. Applying the
same correction to both would distort the initial continuity test.

The exact_rate fields use the full complex wave in the discrete
generator. Finite density variations and finite phase jumps can change
the result, so only the linear_rate fields are compared with the
linear prediction. The synthetic check uses a nonuniform wave and a
real potential, compares the link formula to a centred time difference
of the FFT split step, and verifies sign reversal under conjugation.
No change was made to the solver or transfer normalization. A native
signed readback and cosmological evolution remain separate tests.

### Initial density curvature and a resolution-dependent sign

Coherent and signed readbacks now report contrast_curvature_per_wave
for every injected mode. All coefficients have units of inverse code
time squared except kinetic_fraction and the sign flag. The real and
quadrature components use the measured complex wave density contrast
as denominator. The potential is reconstructed from the two initial
densities using the periodic seven-point Poisson inverse, as in the
first-force reference. The diagnostic requires no additional dump.

For a unit box let K² = 4 sum sin²(q_i/2)/dx², q_i = k_i dx,
C = 1.5 Omega_m a and h = hbar_code. In the linear limit about a
uniform wave the second derivative of the wave contrast is

    delta_w'' = C [(1-f_b) delta_w + f_b delta_b] − (h K²/2)² delta_w.

The Poisson inverse and the Laplacian from the link divergence cancel
for every nonzero mode. The kinetic term contains the Laplacian twice.
The grid therefore retains (K²/|k|²)² of the continuum restoring term.
Use the signed ratio delta_b/delta_w in the gravity term. Out-of-phase
gas can reduce or reverse the initial driving term. The sign comparison
uses the injected linear amplitudes and does not classify stability.

For the full complex wave, differentiate each link current. Write
D = i h Laplacian(psi)/2 and label the forward neighbour r. The
kinetic and potential contributions to the link derivative are

    h Im[conj(D_j) psi_r + conj(psi_j) D_r] / dx
    (Phi_j − Phi_r) Re[conj(psi_j) psi_r] / dx.

Take the negative divergence of each contribution and divide by the
mean wave density. A spatially constant potential cancels. The tests
compare with a centred time difference of the exact current divergence
after FFT split steps with and without a potential.

A synthetic axial mode with four cells per wavelength retains
64/pi^4 of the restoring term. Choose C=1, f_b=0.2, uniform gas,
zero initial velocity and (h |k|²/2)²=1. The continuum curvature per
unit wave contrast is −0.2. The grid gives 0.8 − 64/pi^4, approximately
+0.143. The full link calculation recovers the two linear contributions
to relative tolerance 1e-9 for contrast amplitude 1e-5. Doubling the
mesh at fixed physical mode restores the negative linear sign.
The example demonstrates a spatial discretization error near cancellation.
No result for a cosmological transfer table or a live halo follows.

### Gas minus wave velocity at matched spatial response

The signed and coherent initial readbacks now report gas_minus_wave.
Remove the common sine phase from the complex gas and wave coefficients
to obtain b and w in km/s. For the phase response matrix R(q), split

    b − w = (R b − w) + (I − R) b.

The first term compares the two fields after the same phase projection.
The second isolates the difference between the original gas stencil
and the wave stencil. The two components generally have nonzero cross
power. The output stores twice the real inner product so adding both
squared norms and the cross term reproduces the raw squared norm.
The squared norms refer to individual sine amplitudes, not a volume
normalized cosmological power spectrum. No inverse filter is applied.
The input modes are longitudinal. The phase projection loses information
and cannot recover a general vortical gas flow.

For an axial mode with four cells per wavelength R retains half the
longitudinal amplitude. A manufactured gas coefficient of 0.9 km/s and
wave coefficient of 1 km/s give an input difference of −0.1 km/s.
The unfiltered difference is +0.4 km/s and the matched difference is
−0.05 km/s. The mismatch contributes +0.45 km/s. The cross term is
−0.045 (km/s)^2. At equal inputs the matched difference vanishes even
though the raw difference remains nonzero. An oblique fixture tests
both longitudinal and transverse components.

The density-rate comparison uses the centred gas velocity divergence
and the linearized wave link divergence. Normalize both by the signed
continuum wave rate. For injected longitudinal coefficients vb and vc,
the predicted difference is (vb/vc − 1) q dot sin(q) / |q|².
The nonlinear correction records the exact wave rate minus the linear
wave rate in the same units. The gas divergence does not include a
Riemann flux, pressure response or subsequent evolution. The tests
use manufactured fields only. Native signed-mode results remain open.

### Mode-specific continuity before signed staging

The native signed runner requires reader_modes.json from lagCAMB
b8fd599ad2fdae2e7e08844661bf5a53a82f7111 or a compatible export.
Verify the report and the signed NPZ against the same manifest.
Before writing the GRAFIC files check the redshift, three ordered
wavevectors, inverse-Mpc wavenumbers, gas minus wave velocity transfer,
and the centred response times the velocity transfer. The velocity
transfer here is dimensionless, before applying the sine sign and aH/k.
The staging record retains all three matched rows. Older diagnostic
archives without per-mode checks are insufficient for native staging.

At each selected mode the upstream test compares the five-point
derivative of delta_b minus delta_f in ln a against V_b minus V_f.
The direction is opposite to the global relative norm test. Sample
the signed dimensionless transfers linearly in ln k after restoring
k squared. Multiplication by q dot sin(q) / |q|² predicts the common
linear spatial response. The test flags relative signals below a
float32 storage scale or a large change between the three- and
five-point derivatives. The five per cent tolerance is a diagnostic
choice. A consistent result does not validate absolute gauge conversion
or the nonlinear evolution. The downstream runner rejects unresolved
modes. An artificial sign reversal in the oblique velocity passes the
global norm check when other modes dominate and fails at all three
epochs under the mode-specific test.

### Signed-mode gravity forecast

The signed runner now uses the four JSON reports and NPZ in the same
lagCAMB export (4d6c5662607f5bb2c313f83669fb21e7be338dd9 or compatible).
For each of the three modes at the requested epoch it checks the
interpolated synchronous densities against the NPZ and requires resolved
individual continuity in addition to relative continuity. The direct
evolution and the interpolated table need not agree exactly. The direct
matter source must match the weighted individual direct densities for
both synchronous and coordinate mass contrasts.

In signed_modes.json the gravity_forecast entries use k² times potential
in inverse Mpc squared per unit primordial curvature. Let S be the
synchronous Poisson estimate from the signed table, D the same estimate
from direct evolution, and P the direct relativistic k² Psi. The estimate
is -1.5 (100/c)² (omega_b delta_b + omega_f delta_f) / a with c in km/s
and omega_i = Omega_i h². For q = 2 pi n / 32 the dimensionless vector
response is

    R_i = |q| (8 sin(q_i) - sin(2 q_i)) / (24 sum_j sin²(q_j/2)).

The signed longitudinal difference is (D-P) + (S-D) + S (R dot n_hat - 1).
The middle term includes all differences between direct evolution and
the interpolated transfer table. The transverse vector is S times the
component of R perpendicular to n. Multiply the predicted vector S R
by the stored curvature amplitude and divide by k to obtain the sine
coefficient of the comoving negative potential gradient in inverse Mpc.

The forecast uses a seven-point periodic Poisson operator and a fourth-order
gradient. Manufactured cosine waves check both operators against the FFT
reference. The signed reader saves only the initial state. The forecast
excludes storage rounding, the wave pressure and time integration and
does not measure a native force or change the initial density convention.

### First force from signed transfers

After checking the signed reader and obtaining separate approval, use
the Grammar runner with one CPU, 8 GiB and a one-hour limit.

    sbatch --mem=8G --time=01:00:00 provenance/tools/fdm_grafic_phase.sbatch FULL_REVISION --signed-force TRANSFER_JOB REDSHIFT CAMB_REVISION FULL_BUILD_JOB EXECUTABLE_SHA256

The full CPU build must match the solver tree and compiler configuration.
The 32 cubed gas and FDM test uses the same physics as the signed reader.
It schedules the initial epoch from the GRAFIC header and an unreachable
a=1.1 with noutput=2 and both tout values 1e100. With nstepmax=1,
foutput=1 and fbackup=1000000000, expect two outputs and no backups.
Estimate 16 MiB total and cap each HDF5 file at 32 MiB. Reserve 2 GiB
including checkout and logs. Verify free space and the effective file
/gpfs/kjhan/RAR_QUMOND/runs/fdm_grafic_phase_JOBID/effective.nml before launch.

The signed test compares the stored step-one force with the initial total
density. The spatial potential and force must agree with the discrete
reference to relative L2 of 1e-7. Nearly parallel gas and wave patterns
do not identify separate coefficients. The mixed fixture still tests
both coefficients independently. For wavevector n and curvature amplitude
A, multiply each unit-box force coefficient by
2 pi |n| (H0/c)^2 / (a² A) to recover the forecast units. Remove the
input phase and retain both sine and cosine coefficients. Require vector
error below 3e-5 relative to each predicted vector, allowing for GRAFIC
rounding. The difference from k² Psi is a physical and numerical diagnostic,
not a tolerance on the solver. Check the elapsed wave step and clock before
accepting FDM_SIGNED_FORCE_VERIFIED. Synthetic FFT tests alone do not
establish native execution.

### Individual gas and wave velocities

Use lagCAMB ae654008bbd09a6c15c4218eb3f178e57008d980 or a compatible
producer for signed reader jobs. The reader_modes.json rows now carry
gas_velocity and wave_velocity separately. A common additive error
cancels in gas minus wave. Require agreement with each signed NPZ
velocity at the actual mesh wavevector before writing GRAFIC.

Independently check k/(aH/c) against the density frame. Undo the
sine conversion using -k/(aH) and compare with the direct evolution
velocity in coordinate_counts.json for each species. Reject opposite
signs and zero signals. The velocity_budget in each gravity_forecast
row reports signed interpolation minus direct, direct minus coordinate
count growth, and the sum. The sign test does not impose a bound on the
size of interpolation errors. Review all three terms before evolution.
The two interpolated products share the same table, so agreement there
only verifies the handoff. Synchronous densities are still used for
the diagnostic, with no claim of gauge-consistent production ICs.

For the synthetic cross-repository check set FDM_LAGCAMB to the source
checkout and run test_fdm_signed from tests. The test supplies a mock
transfer table to the lagCAMB export and continuity functions, stages
all three redshifts, and recovers signed complex Fourier coefficients
of both densities and all six velocity components from the float32
GRAFIC files. Native CAMB and lagRamses execution remain separate.

### Direct densities at fixed velocity

The two optional reader modes --direct-synchronous and --direct-count
take the same TRANSFER_JOB REDSHIFT CAMB_REVISION arguments as --signed.
Use the same export and redshift for both. Each mode stages one 32 cubed
initial state, with one scheduled initial dump, no backup and no requested
evolution. Estimate 8 MiB per dump with a 32 MiB cap and reserve 1 GiB
per run. Separate submissions require separate approval.

Both variants use the direct Newtonian velocity transfer at each mesh
wave number for both species. The peak velocity fixes a common curvature
amplitude. The count variant replaces the direct synchronous density by
the coordinate mass contrast from lagCAMB count_rows. Require equality
to the Newtonian density plus the volume shift and the same additive
correction to synchronous density for both species. The gas minus wave
density is unchanged before float32 rounding. The weighted Poisson
source changes even for a common shift.

The signed_modes.json direct_gravity_forecast uses the selected density
and the original seven-point Poisson and fourth-order gradient symbols.
The interpolated table budget remains under interpolated_reference.
Only the original interpolated mode supports --signed-force. Direct
reader completion verifies initialization, not an evolved force or
the physical choice of density gauge. The synthetic lagCAMB export test
compares both species and total density Fourier amplitudes and requires
byte-identical velocity files across the two conventions at each epoch.

### Paired first forces at fixed velocity

After the direct reader tests, the optional --direct-synchronous-force
mode takes the same arguments as --signed-force. The subsequent
--direct-count-force mode requires the same arguments plus the completed
synchronous force job ID. Each run needs separate approval. Use the
signed-force resources and output schedule above for each run. Two runs
produce four dumps in total, estimated 32 MiB combined. No additional
snapshots are required for comparison.

The count run checks the synchronous completion marker and manifests
before reading the force. Require the same analysis revision, transfer
archive, executable digest, namelist and six velocity files. The direct
density amplitudes must agree with the corresponding lagCAMB fields.
For each mode force.json reports the expected count minus synchronous
vector, measured sine and cosine differences and the complex error norm.
The bound is 3e-5 times the sum of the two predicted vector norms by
the triangle inequality. Report unresolved if the expected shift does
not exceed the bound, even when both individual forces pass. A completed
comparison can contain unresolved modes. The bound concerns numerical
agreement only. Neither density convention is thereby selected for
nonlinear cosmology.

### Source cancellation in the first gravitational force

For each signed mode, reconstruct two forces from the first snapshot.
Use gas density and the squared modulus of the wave separately.
Compare the signed complex coefficients with the corresponding
transfer predictions, weighted by 0.022 and 0.12 in physical density
units and passed through the discrete force response. Require a
relative error at most 3e-5 for each component as well as the sum.
The ratio of each source norm to the norm of the predicted sum can
exceed unity when the two sources oppose each other.

In source_budget the gas and wave errors are reconstructed minus
predicted. The solver term is the saved force minus the sum of the
two reconstructions. The latter term includes any mismatch between
the gravity source and the archived pre-drift density. No independent
species weighting can be inferred from a single saved total force.
The real Gram matrix of the three complex error vectors retains
their signed cross terms. Sum all nine entries to recover the squared
relative error of the measured total force up to roundoff.

For the direct pair subtract the synchronous error vectors from the
coordinate-count error vectors. Require the sum to recover the complex
residual of the force shift. Normalize the paired Gram matrix by the
squared absolute error budget so the normalization remains finite even
for a vanishing shift. Both reports use the original two dumps per run.

### Response of the wave density to baryons over one interval

The two-interval refresh check reuses the first wave, the first gas
density and the second wave density. At fixed initial wave, repeat the
first drift–kick–drift with zero potential, the gas potential alone,
the wave potential alone and both. Compute each potential from the
initial source at the initial scale factor. Denote the resulting wave
densities by F, G, W and B and the measured second density by M.

The change from the initial density I to M has five contributions in
wave_response order. Free propagation gives F − I. The two separate
responses are G − F and W − F. The interaction is B − W − G + F.
Finally M − B records the replay discrepancy. The interaction measures
nonadditivity of the wave density after the second half drift. The
Poisson solve remains linear. A uniform source gives no kick under
periodic mean subtraction.

Apply the second Poisson and force operators at the second scale
factor to each contribution. Keep the gas density at the second epoch
fixed for all force differences. Divide each force by the norm of the
reconstructed second total force. Summing the entries of the resulting
Gram matrix gives the squared relative change from replacing the old
wave source. Check against the independent stale-source diagnostic.
Inspect the signed cross terms for cancellation. The replay discrepancy
includes discretization and storage differences. No new dump enters
the check. The short periodic response does not measure the effect of
gas on an evolved galactic rotation curve.

### Common-epoch timestep refinement

The first Grammar attempt, 1765029, stopped before initialization
because the reference epoch differed in string formatting. Grammar
job 1765032 validates the epoch numerically and reuses the signed
synchronous and coordinate-count initial fields validated by jobs 1764758 and
1764827. The executable, gas settings, wave mass, initial velocities
and periodic \(32^3\) mesh stay fixed. For each density convention
we limit the fractional expansion step to 0.025 and 0.0125 and
land on the final scale factor of the original two-step record,
\(a=0.0122774244052339\). Each of the four cases writes the initial
and final HDF5 states. The expected total is about 59 MiB, and the
eight snapshots have an aggregate cap of 256 MiB. No backups or
periodic dumps are scheduled.

The [comparison](tools/fdm_timestep_convergence.py) checks
matching gas and wave clocks and endpoint times, identical initial
mass fields within each convention, and gas and wave mass conservation.
It compares the gas and wave density contrasts and the wave after
removing a spatially constant phase offset. Applying the discrete
Poisson and force operators to the density differences at the common
endpoint gives a same-epoch force comparison. The saved native force
can correspond to the input of the most recent substep, so it is
not used in this particular comparison. We compare the size of the
density-convention difference with the coarse-to-fine changes.
Time refinement alone cannot establish a physical gauge convention
or spatial convergence in a halo.

### Group 434 wave resolution before a galaxy run

The Group 434 parent box spans 25 \(h^{-1}\mathrm{Mpc}\), with
\(h=0.6736\) and a provisional \(M_{200\mathrm{c}}=1.6151\times
10^{11}\,M_\odot\) from the [parent selection and resolution
budget](results/lcdm_g434_enclosing_z99_1746560/README.md).
The corresponding spherical scale is \(R_{200\mathrm{c}}=115.3\)
kpc and \(V_{200\mathrm{c}}=77.6\,\mathrm{km\,s^{-1}}\) at
\(z=0\). Circular speed in the disc and wave velocities need to
be measured independently of this halo scale.

For a physical velocity \(v\) and mass \(m=10^{-22}\) eV/\(c^2\),
\(\lambda_{\rm dB}=h_{\rm P}/(mv)\), where \(h_{\rm P}\) is Planck's
constant. At \(z=0\) the physical cell width of level \(L\) is
\((25/0.6736)\,2^{-L}\,\mathrm{Mpc}\). The following speeds are
assumed design values. They span the parent halo speed and
illustrate the cost of faster wave motion.

| Speed in km/s | Wavelength in kpc | Level for 4 cells | Level for 8 cells | Level for 10 cells |
| ---: | ---: | ---: | ---: | ---: |
| 50 | 2.409 | 16 | 17 | 18 |
| 100 | 1.205 | 17 | 18 | 19 |
| 200 | 0.602 | 18 | 19 | 20 |

The existing level-12 and level-13 limits correspond to 9.06
and 4.53 kpc at \(z=0\). The code's four-cell refinement trigger
is a lower resolution criterion. In the tested axis-aligned
linear initialization stencil the in-phase velocity-amplitude
response at \(n\) cells per wavelength is \(\cos^2(\pi/n)\).
The response reaches 0.90 above 9.764 cells per wavelength.
This supplies a velocity-initialization design scale. It does
not bound nonlinear density or force convergence, and the
wave-fluid interface also needs validation if a hybrid solver
is used. A galaxy run should compare the reconstructed force
at the selected disc radii across refinements and report
the local distribution of wavelength relative to cell width.
The CDM particle-count target does not determine the FDM wave
resolution.

### Same-mesh cosmological continuation to the common epoch

The [matched level-9 calculation](results/fdm_g434_hjm_matched_mesh_1768094/)
compares the HJM and wave representations from the same initial fields at
redshift 95. Their native force relative RMS difference is 0.76877 per cent.
At the common level-8 comparison resolution it is 0.76881 per cent, compared
with 0.78650 per cent when the HJM history uses level 8. The prior comparison
at redshift 85.8723 used different native grids and gave 2.962 per cent.
The new continuation tests whether the discrepancy grows on a matched mesh.

On 17 December, Grammar job 1768464 was submitted as a one-interval restart
check, followed by job 1768465 with an afterok dependency on the check. Both
use 32 CPU tasks and 192 GiB. The time limits are 40 minutes and 3 hours.
The pinned runner revision is `6b5d0aa57b15da041acf8f3afc6a1bee704d2386`.
The earlier native HDF5 restart build 1767738 matches the HJM donor
binary used in job 1768094. The existing wave endpoint 1767746 and coarse
comparison 1767748 are reused. No wave rerun is required.

The restart check uses a dummy future schedule of `aout=1.1`, one accepted
interval from coarse step 21, `noutput=1`, `tout=1e100`, and periodic output
and backup intervals of one billion. No new snapshot is allowed. The target
uses one final entry `aout=0.011511148041794801`, with the same suppressed
periodic clocks. One new snapshot of approximately 31.14 GB is expected
from the measured size of the parent snapshot, with a 40 GiB upper limit.
Free space at submission was 190339361013760 bytes. The runs use the
adiabatic gas fields with no stellar or AGN formation, cooling, chemistry,
dust or radiation transport, an all-HJM level-9 mesh with quantum pressure,
and direct FFT gravity. The target is a numerical solver comparison at the
common epoch. It does not represent a galaxy formation calculation.

The runner writes and checks the effective namelists at
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_g434_parent_restart_1768464/effective.nml`
and
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_g434_parent_restart_1768465/effective.nml`.
The target requires a verified restart marker and matching manifest. Final
checks include clock closure, mass conservation, positive raw gas internal
energy, matched endpoint times, and same-mesh and common-level-8 force
comparisons. Both jobs completed. In the [archived comparison](results/fdm_g434_hjm_restart_1768465/README.md), the
native level-9 force difference is 2.96198 per cent of the total wave
force RMS. On the common level-8 analysis mesh it is 2.96212 per cent,
compared with 2.96206 per cent for the earlier level-8 HJM history.
Increasing the HJM mesh resolution thus changes little in the measured
difference at this epoch. The wave and HJM comparison measures a
representation difference and gives no individual solver error bound.

### Common-epoch CDM and wave force comparison

Grammar [1918830](results/fdm_g434_cdm_z86_1918830/README.md) compares
the stored Group 434 ΛCDM and FDM outputs at redshift 85.8723. The
common periodic reconstruction gives a total force RMS difference of
7.72 per cent at 256 cubed and 6.83 per cent at 128 cubed. For
wavenumbers below 1 h/Mpc, the difference is 2.88 per cent on both
meshes and the force cross-correlation is 0.99988. The ΛCDM history
uses adaptive refinement and cooling, while the wave history uses a
uniform mesh and adiabatic gas. The comparison measures the combined
effect of the two simulation configurations before stellar formation.

### Generated force harmonics in the periodic gas and wave test

Grammar job 1765652 uses the stored signed synchronous density and
Newtonian velocity perturbations as a controlled fixture. It scales
the same three input modes by +1000 and -1000 and integrates both
signs on 64³ and 128³ periodic cells with identical expansion,
gravity and wave settings. The triangle inequality gives an initial
wave speed ceiling of 1.626 km/s. For the recorded initial physical
box length of 372.45 kpc, the ceiling corresponds to about 12.7
cells per de Broglie wavelength even on the coarser mesh. This is
an initial phase-resolution check.

The analysis reconstructs acceleration from gas and wave densities
at each saved epoch. Half the sum of the opposite-sign force fields
cancels their linear response. At the pair sums, pair differences,
and doubled seed wavevectors, subtract the initial even force from
the final even force before comparing resolutions. Normalize the
generated force by the final odd seed-mode force. Also compare the
complex change vector directly across grids to distinguish
convergence of the generated signal from convergence of the
much larger seed-mode response. The experiment tests nonlinear
mode coupling in a prescribed periodic fixture. It does not select
the physical density convention or supply a galaxy prediction.

The four effective namelists lie under
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_spatial_convergence_1765652`.
Each schedules one initialization dump and one final dump at
`a=0.012277424405233901` with `noutput=2` and
`aout=0.009899999778717757,0.012277424405233901`.
The run disables periodic outputs and backups, and budgets 2.1 GiB
for eight snapshots with a 3 GiB cap. The launch record shows
188,638,000,316,416 bytes available before initialization.

Grammar analysis job 1765717 depends on successful completion of
1765652. The former job 1765712 was replaced while pending after an
isolated import check identified a missing packaged module. The
replacement reads the same eight completed snapshots and adds no
simulation outputs. It measures the gas and FDM wave contributions
using the same linear discrete Poisson operator and the same physical
Fourier modes, each with its own initial even response subtracted.
Their complex vectors must sum to the total generated force.
The report includes the gas and wave norms and their signed cross
term, since the squared norms alone cannot distinguish reinforcement
from cancellation. Its 64-to-128 grid differences use the respective
128-cubed component norms. Both results describe the controlled
periodic fixture, with gas and wave mutually coupled during evolution.

Both jobs finished successfully. The generated harmonic force at
128³ is 0.0113862 per cent of the final seed-mode force. The
64³–128³ difference is 7.7419 per cent of the finer harmonic
vector. The 128³ wave force has 0.878 of the total generated
norm, and the gas–wave cross term supplies 21.42 per cent of the
total squared norm. The [evolution result](results/fdm_nonlinear_force_1765652/)
and [source analysis](results/fdm_nonlinear_sources_1765717/)
record the checks and measured values.

### Native AMR bridge to the FDM zoom

Astra 6.3 reviewed the native multilevel timestep at revision
`ef2891bb`. In the [current AMR driver](../patch/lagRamses/amr_step.jaehyun.f90),
multilevel FDM advances before selection of the new CFL step.
Fine-level recursion can change the coarser interval after the CFL
choice. Moving the advance just past the CFL selection would still
leave the final parent interval unverified. Establish one interval
contract per level for the gas, wave and HJM advances. Verify which
time-level of coarse boundary state and potential each fine
substep reads before changing call order. Keep the exercised
uniform wave path as a regression reference.

The [native reproduction](results/fdm_amr_clock_baseline/) recorded
zero FDM advance on the first nonzero gas step. A partial L7 mesh
also exposed an earlier reflux failure because the GRAFIC
initializer left covered parents empty. Revision `e7cf560e`
initializes those parents from the same seed field and counts only
leaf volumes in the mass inventory. Build 1765768 and
[run 1765770](results/fdm_amr_init_1765770/) verified that both
representations completed four steps with 4096 refined octs and no
early reflux failure. The same run measured eight clock mismatches
per case, so the initialization repair does not fix time ordering.

Revisions `8dbd045c` and `d74b66f4` add a shared-interval path for
gas and FDM without particles or AMR subcycling. Once the finest
occupied level has selected its interval subject to every parent
cap, the time driver completes its stop check and advances FDM
parent first, at the original simulation time, before advancing the
global clock. The normal AMR restriction still runs on unwind.
Build 1765785 and dependent run 1765787 exercise all-wave and
HJM–wave patches with no snapshot or backup outputs. The verifier
requires exactly one parent-first FDM dispatch per level for each
completed step, agreement with the Godunov interval, and variation
of the accepted interval over the short run. This checks the time
accounting, while the existing discrete boundary representation and
reflux still need transport and convergence measurements.

After the scheduler correction, compare an all-wave run against an
L6 HJM and L7 wave run on the same fixed two-level leaf geometry.
Use the signed periodic fixture with a nonzero normal mass current
through a partially refined patch. Keep the fine wave integrator,
gravity, gas parameters and output epochs common. A subcycling
validation must include two fine steps per coarse step, a changed
or clipped interval, both active representations, and nonzero
transport across the shared faces.
Check the [clock records](../tests/check_fdm_clock.py) from the first
completed step, and check gas and FDM mass, normal current and
the discrete continuity residual. Reconstruct same-epoch force
errors near and away from the interface, using the uniform 128-cubed
run as an additional spatial reference. Compare interface errors to
the generated harmonic scale before extending the solver to a
production zoom. The legacy refinement test enables PIC and
disables hydro and HJM, so its mass check does not cover this case.

[Grammar 1765787](results/fdm_amr_sync_1765787/) verified the
synchronous repair on the fixed L6–L7 patch. Both representations
completed four varying common intervals with no FDM–gas mismatch
and no terminal dispatch. The [initialization-only test](results/fdm_amr_init_1765770/)
had eight mismatches in each representation. The shared parent and
fine limits did not separate in the synchronized fixture, so a
fine-driven interval contraction still needs a direct test.

Grammar job 1765791 depends on the verified synchronous clock
test 1765787. It compares all-wave AMR, HJM–wave AMR and an
all-wave 128-cubed periodic reference initialized from the same
signed mode fixture. Each calculation saves its initial state and
one matched endpoint at `a=0.0101`, with periodic outputs and
backups disabled. The eight-clock-mismatch baseline is outside
that run. The six dumps have an estimated total size of 1.25 GB.
The launcher requires at least 4 GiB available and caps each AMR
dump at 160 MiB and each uniform dump at 672 MiB. It records the
effective inputs in the run directory
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_interface_1765791`.

The analysis reconstructs the force from synchronized saved gas
and FDM densities on the same periodic mesh. Each arm subtracts
its own initial force. Compare the changes on both sides of
the interface within four fine cells and in the remaining
interior and exterior. Measure gas and FDM mass drift and the
change in their inventories inside the fixed refined region.
A regional inventory change is an integrated diagnostic. It
does not determine a face-resolved flux or its convergence
with timestep. The experiment uses no AMR subcycling.

[Grammar 1765791](results/fdm_amr_interface_1765791/) completed
all three histories. At the fine interface the HJM–wave and
all-wave AMR force changes differ by 30.04 per cent of the
all-wave AMR change. Their FDM mass drift stays below 7.8e-13
in magnitude. [Grammar 1765809](results/fdm_interface_bands_1765809/)
finds that the force-change difference remains 29.25 per cent
after retaining only integer modes with radius at most eight.
The initial long-wavelength AMR force agrees to roundoff across
the two representations. The separate uniform reference starts
with a different mapped field. The results motivate an explicit
boundary flux and convergence check before production.

The first tighter-CFL trial, 1765803, retained the same expansion
cap at both levels. HJM forces CN in the wave branch, so
[1765828](results/fdm_amr_fine_cfl_1765828/) used an explicit
all-wave control. The L7 cap shortened the first parent proposal
from 0.0555623 to 0.0345840 in code time. All four parent proposals
were shortened. FDM and gas used the accepted interval with zero
mismatches at either level. The constant fine cap was expected,
so the audit uses the changed parent proposal as the acceptance
test in place of interval variation between steps. The result
measures parent retiming with no AMR subcycling.

### Design for two fine steps per coarse step

Astra 6.3 reviewed the native scheduling and flux updates. After
computing the first child bound, the second bound is still unknown.
The first fine state has to evolve before the driver recomputes
the second CFL limit. Reuse the current gas rule that adds the
two accepted child intervals for the parent. Preserve the
synchronized control, then target a fixed two-level HJM parent
and CN wave child, second-order splitting, and no particles or
additional sources.

Keep the parent start density, unwrapped action and potential.
Construct a temporary HJM predictor for the coarse boundary
state over the parent's proposed interval. After the terminal
check, advance each fine step using temporally interpolated
boundary values at the drift midpoints. Restrict the covered
father from the current fine state at each child start. Use the
same face value in the CN update and in the fine flux credit.
Keep the MPI-reduced fine credits in a separate register
while the parent state remains at the beginning of the interval.
After both children accept their steps, advance the parent over
their sum with the saved start potential, apply the credits
once, restrict and refresh the ghosts, and complete the gas
advance. This avoids a rollback of the whole hierarchy.

Require a nonzero current across the selected faces. The signed
mass gained by the fine wave must cancel the independently
measured parent credit after accounting for the two cell volumes.
Record clipping, the CN residual, the continuity residual and
the sensitivity to the timestep. A matched clock with a vanishing
interface current or nonclosing flux does not verify coupling.
The all-wave coarse FFT already transfers amplitudes to its
descendants, so it needs independent flux accounting before using
the same scheduling approach. Revision `bc9f2aa1` implements the first HJM–wave path behind
`RAR_FDM_HJM_SUBCYCLE=1`. It uses two active levels without
particles, stellar sources, sinks, or radiative transfer. The
temporary parent fields retain the HJM end-state predictor and
the coarse start potential. The fine CN half-drifts interpolate
the neighboring coarse density and unwrapped action at one
quarter and three quarters of each accepted child interval.
They refresh covered parents at each child start. Coarse leaf
credits remain in a register until the coarse HJM update over
the two accepted intervals has completed. A nonleaf credit or
a proposed density below the floor stops the experiment.
The case deliberately leaves the native all-wave path separate.
The predictor arrays scale with allocated cell indices and would
need a separate memory assessment for a large live AMR zoom.

Grammar build 1765870 and job 1765872 exercise four coarse
steps of this new path on the fixed L6–L7 patch. The effective
namelist is
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_clock_1765872/hjm_wave/effective.nml`.
It uses the usual unreachable scheduled output at 1.1 with a
dummy time of 1e100 and disabled periodic and backup clocks.
The job expects no snapshots or backups. It verifies four
half-drifts per coarse step, each accepted fine interval, their
sum at the parent, and one application of the deferred mass
credits. A synthetic verifier check already covers unequal
child intervals and rejects an inconsistent parent interval
or credit. In [job 1765872](results/fdm_hjm_subcycle_1765872/)
the clock and deferred register matched, while a weak early
transfer made the mass residual exceed the 1e-6 relative
criterion at CN tolerance 1e-10. At tolerance 1e-13,
[job 1765897](results/fdm_hjm_subcycle_1765897/) passed with
four parent steps, eight fine steps, zero clock mismatches
and a maximum normalized signed mass residual of 1.07e-9.
The fine intervals were equal within each native parent step.
MPI boundary crossing, unequal child steps and convergence
of the regional force changes remain to be tested.

Grammar build 1765843 and synchronous comparison 1765845
prepare the measured flux reference for that repair. With
`RAR_FDM_FLUX_AUDIT=1`, each fine CN half-drift reports the
signed and unsigned mass exchange along the six face normals.
It also reports the change in the fine wave's norm and the
requested and realized parent credits after the MPI reverse
exchange. The audit records omitted credits and the accumulated
difference between requested and applied parent changes. A
separate CN residual recomputed from the solved correction
supplies a mass-error bound. These records use code volume units.
Verification requires nonzero transport and active faces in
all six directions. The diagnostic neither modifies the flux
formula nor commits a new integration interval.

[Grammar 1765845](results/fdm_amr_flux_1765845/) measured eight
fine CN half-drifts with nonzero transport in all six directions.
The realized fine-wave change plus parent credit closes to
5.01e-9 of the unsigned face exchanges. The reconstruction of
the signed wave transfer agrees with the sum of the applied
parent transfers within the independently recomputed CN residual
mass bound. This establishes the synchronous conservation
reference before implementing the subcycle predictor and credit
register.

The effective namelist for 1765845 is
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_clock_1765845/hjm_wave/effective.nml`.
It uses the same 4096-oct patch and four synchronous intervals.
The sole scheduled scale factor is the unreachable 1.1, with
`tout=1e100` and both periodic clocks set to one billion.
Expected output is logs and compact JSON, with zero HDF5 dumps
or backups. Check the diagnostic closure before redirecting
the parent credit into the proposed subcycle register.

Grammar build 1765914 and native run 1765916 extend the
subcycle clock and flux verification to two MPI ranks. The
CN observer reports the number of faces whose parent credit
belongs to another rank and their unsigned transferred mass.
The two-rank test requires nonzero remote exchange during
each fine half-drift and still requires closure of the
accumulated parent credit. It writes no simulation snapshots.
Its effective namelist is
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_clock_1765916/hjm_wave/effective.nml`.
The only scheduled scale factor is the unreachable 1.1 and
both periodic output counters are one billion. Run 1765916
completed the RAMSES evolution, but every fine half-drift
reported zero remote faces and zero remote transferred mass.
The original patch did not exercise inter-rank parent credits.

Grammar 1765919 uses the verified one-rank executable to
compare HJM–wave runs with and without subcycling at the
same scale factor and CN tolerance. Both runs start from
the same fixed patch and signed GRAFIC modes. The previous
all-wave AMR and uniform controls are reused. The runner
writes four AMR snapshots, two per new arm, at initialization
and at scale factor 0.0101. The periodic output and backup
clocks are disabled. The four files are budgeted at about
0.32 GB and each is capped at 160 MiB. The launcher requires
at least 4 GiB available and records the two effective
namelists under
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_interface_1765919`.
The result measures the effect of the subcycled integration
on this early force history. It does not establish spatial or
temporal convergence of a galaxy.

[Grammar 1765919](results/fdm_subcycle_interface_1765919/)
completed both HJM histories with the same CN tolerance and
endpoint. The subcycle schedule changes the force-change RMS
by 1.455 per cent at the fine interface relative to the
synchronous force-change RMS. The difference is 0.774 per cent
when keeping Fourier radii up to eight. Both conserve the
global mass at the stored precision. The accumulated wave mass
inside the refined patch differs by 15.5 per cent, which still
requires time and spatial convergence tests. Run 1765924 uses
a stronger synthetic phase gradient and an adaptive wave CFL.
Both accepted child intervals remained equal with the reduced
Courant factor shared by the HJM and wave levels. The run
failed the unequal-interval test.

Grammar build 1765968 compiles revision `f848812e` for two
four-step tests. Run 1765969 moves a corner of the fine patch
to the Hilbert midplanes to test remote parent credits with
two MPI ranks. Run 1765970 applies a wave Courant factor of
`2e-6` while keeping the HJM Courant factor at 0.5. The
phase-limited wave then has an independent timestep constraint.
Both jobs depend on the same isolated build.
The effective namelists are at
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_clock_1765969/hjm_wave/effective.nml`
and
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_clock_1765970/hjm_wave/effective.nml`.
Both retain the unreachable scale factor 1.1 and proper-time
output sentinel `1e100` with periodic output and backup
counters of one billion. The jobs expect zero dumps and zero
backups. The runner budgets 2 GiB in available space for
inputs and diagnostics. The filesystem showed 172 TiB available
before submission and the runner rechecks at startup.

[Both follow-up tests passed](results/fdm_subcycle_validation_1765969_1765970/).
Run 1765969 exchanged parent credits across MPI ranks on 1536
faces in each of 16 fine half-drifts. Run 1765970 used unequal
child intervals on all four accepted parent steps. Both kept
identical gas and FDM clocks and closed the parent mass balance
within 1.16e-9 of the unsigned face transfers.

[Grammar 1765986](results/fdm_subcycle_joint_1765986/) combined
the two tests in the same execution on two MPI ranks. All four
parent steps used unequal children. The 16 wave half-drifts each
transferred mass across 1536 remote faces. The largest parent-step
closure residual was 9.48e-12 of the unsigned face exchange.
The run wrote no snapshots or backups. Its effective namelist is
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_clock_1765986/hjm_wave/effective.nml`.
The runner measured 188133928861696 free bytes before execution.
[Grammar 1765993](results/fdm_amr_temporal_1765993/) measured
force differences at the same endpoint on the fixed L6–L7 mesh
with maximum accepted parent intervals in a ratio of 4 to 2 to 1.
From the first to the second interval halving, the discrepancy
decreased from 0.599 to 0.303 per cent on the fine side of the
interface and from 1.71 to 0.857 per cent on the coarse side.
Both percentages use the force change of the shortest-interval
history as the reference. This establishes temporal contraction
on the fixed patch. A spatial refinement sequence and galaxy
accelerations remain to be tested.

Grammar 1766018 extends the same fixed physical patch to base
grids of 32 and 128 cells per side with HJM on the base grid and
wave evolution on the single refinement level. The 64-cell case
uses the shortest-interval run of Grammar 1765993. The new
branches retain the same expansion timestep cap and use the same
signed initial modes sampled on their native grids. The analysis
compares the accepted intervals and reconstructs force changes
with the same Poisson operator after conservative mass deposition
on a 128-cubed mesh.

The run writes the initial and final state of each new branch.
The only scheduled scale factors are 0.009899999778717757 and
0.0101. The first triggers an initial dump at approximately 0.01.
No backups are scheduled. The expected new HDF5 payload is
approximately 1.10 GB. The filesystem had 187788167217152
free bytes when the job started. The effective inputs are
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_spatial_1766018/mesh32/effective.nml`
and
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_spatial_1766018/mesh128/effective.nml`.
The job reuses the checked initial-condition files generated by
1766011. Job 1766004 stopped at a missing Python dependency,
and 1766011 stopped at an incorrect relative GRAFIC path. Both
stopped before integration and wrote no snapshots.

[Grammar 1766018 completed](results/fdm_amr_spatial_1766018/)
with the same 13 accepted parent intervals at every spatial
resolution. From the 32-to-64 comparison to the 64-to-128
comparison the force-change discrepancy decreased from 32.77
to 12.19 per cent on the fine side and from 26.90 to 21.67 per
cent on the coarse side. Restricting both forces to Fourier
radii up to eight leaves approximately ten per cent discrepancies
on both sides in the finer comparison. This identifies spatial
discretization as the larger measured sensitivity on the
registered patch. The analysis does not yet establish the
accuracy of native forces at galaxy radii.

[Grammar 1766041](results/fdm_amr_spatial_sources_1766041/)
partitioned the reconstructed force-change discrepancy without
another simulation. For base 64 versus base 128, the FDM term
accounts for 98.5 per cent of the squared discrepancy on the
fine side and 79.8 per cent on the coarse side. The gas–FDM
cross term accounts for 18.1 per cent on the coarse side.
Direct final-force differences are 1.34 and 1.03 per cent
relative to the finest final force RMS, respectively.
A comparison of wave-only and HJM–wave evolution at common
resolution would help separate solver representation from
errors shared by both discretizations.

Grammar 1766056 adds synchronous all-wave controls for the
base 64 and 128 cases and a synchronous HJM–wave control for
base 64. The latter holds the representation fixed while
changing the fine-level schedule relative to the existing
subcycled case. Synchronous HJM and all-wave then share the
schedule. The coarse HJM configuration disables quantum
pressure as in the original spatial test. A contrast between
synchronous HJM and all-wave therefore includes the coarse
quantum-pressure approximation and the way the coarse
state is represented, in addition to changes at the interface.

The job reuses the same IC files and short parent timestep cap.
Each of the three new branches writes an initial and a final
snapshot with scheduled scale factors 0.009899999778717757 and
0.0101. The first threshold writes the state at approximately
0.01. The expected payload is 1.35 GB with no backups.
Available space at startup was 187581606133760 bytes.
The effective inputs are under
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_wave_1766056` in
`wave64/effective.nml`, `wave128/effective.nml` and
`hjm_sync64/effective.nml`.

[Grammar 1766056 completed](results/fdm_amr_wave_controls_1766056/).
All five histories used the same 13 parent intervals.
Across base resolutions 64 and 128 the all-wave histories
differ by 1.87 per cent on the fine side and 1.10 per cent
on the coarse side in the final force relative to the
finest all-wave reference. At base 64 the synchronous
HJM–wave and all-wave histories differ by 2.57 per cent
on the fine side. Changing only the HJM subcycle schedule
gives 0.0179 per cent there with the same normalization.
The result establishes a spatial sensitivity common to
the wave and hybrid histories and a separate dependence on
the full HJM approximation. Testing the coarse HJM quantum
pressure and its interface with the wave level separately
is necessary to attribute the representation difference.

[Grammar 1766078](results/fdm_amr_quantum_pressure_1766078/)
enabled the coarse HJM quantum-pressure term in the base-64
synchronous control. The deposited initial gas and FDM densities
were identical to those of the QP-off control. The parent and
wave clocks remained the same. Relative to the final force in
the base-128 all-wave case, the QP-on and QP-off final
accelerations differ by 2.96e-10 and 5.01e-10 on the two sides
of the refinement interface. The discrepancies between the
synchronous HJM–wave and all-wave cases remain 2.57 and
0.322 per cent. This test rules out the omitted term in the
current coarse HJM stencil as the explanation for the measured
discrepancy on this smooth patch. It leaves the representation
and coarse–fine boundary treatment to be investigated.

The effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_qp_1766078/hjm_qp64/effective.nml`.
The run wrote its initial and final states and no backups.
Available space at startup was 187516309209088 bytes.

[Grammar 1766087](results/fdm_amr_boundary_sources_1766087/)
used the existing wave and HJM snapshots to localize their
discrepancy. The initial acceleration RMS difference never
exceeded 1.35e-14 of the all-wave final reference. The
evolved FDM source within two common-grid cells of the
boundary occupies 1.12 per cent of the box and contains
68.6 and 80.8 per cent of the squared density difference
at base 64 and 128, respectively. Region-wise Poisson
reconstruction shows that the finer interior supplies most
of the signed force projection on the fine side of the
boundary, even though the largest local density differences
are concentrated closer to the interface. The diagnostic
localizes the error and leaves the causal interface or
discretization operation unresolved. The job wrote no
simulation snapshots.

[Grammar 1766106](results/fdm_amr_patch_shift_1766106/)
translated the base-64 refinement patch by 20 base cells
along x without translating the density or velocity modes.
The two new synchronous histories matched the parent
clock of the original controls. The squared evolved FDM
source difference concentrated at the active interface.
Its share within two cells per side of the 128-cubed
analysis grid changed from 68.55 per cent at the original
interface to 74.92 per cent at the translated interface.
The old interface band contained less than one part per
million of the discrepancy after translation. This
isolates the AMR geometry as the location-setting factor.
The particular interface operation remains to be isolated.
The job wrote the initial and final state of each branch
and no backups. The measured HDF5 payload was 270284672 bytes.

[Grammar 1766122](results/fdm_amr_reflect_probe_1766122/)
tested a matched reflecting CN diagnostic. The fine wave
boundary becomes Neumann and the corresponding parent mass
credit is disabled. The same-binary connected control transfers
1.6204e-7 net FDM mass into the fine patch. The reflecting
candidate changes fine mass by 1.80e-19 code units over the
history. Both conserve global mass and retain the same
accepted gas and FDM clocks. The final-force discrepancies
relative to the all-wave comparison increase from 2.57 to
2.69 per cent on the fine side and from 0.322 to 0.666 per
cent on the coarse side. The fine boundary condition and
its exchange alone do not account for the discrepancy with
the all-wave evolution. This test leaves the coarse FFT and
its associated transfer down the fine subtree open as a
separate numerical difference. Astra 6.3 reviewed the
controlled design and diagnostic interpretation.

[Grammar 1766145](results/fdm_amr_fft_transfer_1766145/)
measured the mass redistribution through the all-wave base FFT
and compared it with HJM boundary exchange over the first 12
matched parent steps. FFT transfer depleted 6.67e-8 code mass
units in the boundary octs and added 3.00e-7 in the interior.
The accumulated parent prediction and child rescale mismatched
by 3.25e-17 in absolute code mass units. HJM boundary transport
increased the refined wave mass by 1.41e-7 in the same intervals.
The total FFT increment of 2.33e-7 is therefore 1.65 times the
HJM increment for this test. The measurement distinguishes
the update budgets. An intervention that controls FFT transfer
with a consistent global budget is still needed to determine
its effect on the force mismatch.

The effective namelists are under
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_fft_transfer_1766145`
in `all_wave/effective.nml` and `hjm_wave/effective.nml`.
The run scheduled only the unreachable scale factor 1.1,
with `tout=1.0d100` and both periodic counters at one billion.
It wrote no snapshots or backups.

[Grammar 1766164](results/fdm_amr_uniform_transfer_1766164/)
tested the spatial distribution of the all-wave coarse FFT
transfer. A patch-uniform amplitude factor preserves the
instantaneous covered mass target and fine phases. Covered
parent densities are then made consistent with their child
densities without changing parent phase. The probe and the
native history used the same binary and accepted intervals.
The shared-state first drift gave the same net fine gain to
3.12e-17 code mass units but a 4.37e-9 L1 difference in the
assigned mass. The native-to-HJM final force discrepancy
decreased from 2.57 to 1.54 per cent on the fine side and
from 2.89 to 1.30 per cent in the fine interior. The
differences are relative to the finest all-wave final force.
This establishes sensitivity to the local transfer pattern
and its feedback at fixed instantaneous mass budget. It does
not establish the physical accuracy of a uniform transfer.
Astra 6.3 reviewed the controlled design.

[Grammar 1766179](results/fdm_amr_uniform_reference_1766179/)
added a uniform 128-cubed Schrödinger–Poisson and gas control
on the same 13 accepted parent intervals. The native and
patch-uniform base-64 transfer histories start with the
same acceleration field on the common mesh. Relative to
the uniform final reference, their final discrepancies on
the fine side of the interface are 7.52 and 6.54 per cent.
On the coarse side the discrepancy grows from 1.16 to
1.20 per cent. The native base-128 AMR history reduces the
coarse-exterior difference but ends 8.63 per cent from the
uniform reference in the fine-interface band, where it
starts 0.021 per cent away. The comparison therefore supports
a contribution from coarse–fine coupling and gives no
evidence that increasing the base resolution alone cures it.
The uniform grid is an independent numerical reference for
the registered periodic problem. A finer uniform reference
and an interface treatment with local mass transfer remain
needed for quantitative galaxy-force validation.

The effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_uniform_reference_1766179/uniform/effective.nml`.
The run wrote two snapshots totaling 973282240 bytes and
no backups. Free space before launch was 187135265079296
bytes.

[Grammar 1766208](results/fdm_amr_covered_kick_1766208/)
tested the omission of the potential kick on covered base
cells that participate in the coarse FFT. The two histories
shared the initial state and first FFT half drift. The probe
rotated 4096 covered cells per kick with a first-kick phase
RMS of 0.00323 rad. Its next FFT changed the signed mass
transfer into exposed octs from −5.09e-10 to −5.94e-10 code
mass units. The final fine-interface acceleration discrepancy
from the uniform reference changed from 7.5158 to 7.5145
per cent. The missing rotation accounts for little of the
measured force discrepancy in this fixture. The specific
test did not vary the potential gauge or impose a stronger
potential. Astra 6.3 reviewed the paired diagnostic.

[Grammar 1766232](results/fdm_composite_kinetic_1766232/)
tested a shared Hermitian coarse–fine kinetic operator
in a standalone periodic free-wave problem. Crank–Nicolson
advances all leaves together. The transverse interpolation
variant satisfies the interface affine test and closes
the midpoint mass exchange to 3.53e-16 code mass units
at base 32. The fine-interface force-change discrepancy
decreases from 5.96 to 1.69 to 0.385 per cent of the
analytic final acceleration RMS across three resolutions.
At the finest mesh the two-point control gives 0.417
per cent and a smaller signed packet-transfer error.
Astra 6.3 reviewed the flux design and interpretation.
These results support a shared kinetic operator for
another native implementation step. They do not verify an
integrated gravity solver or adaptive cosmological evolution.

[Grammar 1766242](results/fdm_amr_composite_native_1766242/)
integrated the shared kinetic operator in lagRamses with gas
and self-gravity. The native prototype uses the accepted
synchronous gas interval and the existing leaf potentials,
and is guarded to one rank and a fixed periodic two-level
mesh. On the registered patch the maximum composite relative
CN residual was 1.20e-16. The midpoint interface current
balanced the fine wave mass change to 2.28e-16 code mass
units at each half drift. Relative to the matched uniform
wave reference, the reconstructed final acceleration
discrepancy decreased from 7.40 to 4.72 per cent in the fine
interior and from 7.52 to 5.12 per cent in the fine-interface
band. Exterior agreement stayed at about 0.81 per cent.
The remaining force error requires a spatial-refinement
test before adapting this path for galaxy simulations.
Astra 6.3 reviewed the integration conditions.

The effective namelists are under
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_composite_native_1766242`
in `native_wave/effective.nml` and `composite_wave/effective.nml`.
The experiment wrote two initial and two final snapshots and
no backups. Available space at launch was 186840103518208
bytes.

[Grammar 1766266](results/fdm_amr_composite_spatial_1766266/)
compared the live composite wave step at base 32, 64 and
128 with the same fixed physical patch and the same 13
actual time intervals. On the fine side of the interface,
adjacent differences in the final acceleration decreased
from 5.94 to 1.33 per cent of the uniform reference final
RMS. The corresponding discrepancies of the composite
solutions from the uniform 128-cubed control were 7.21,
5.12 and 5.11 per cent. Thus the composite sequence
contracts while a comparison discrepancy persists. The
finest run includes 2326528 leaves and 24576 shared faces
and has maximum fine interface mass balance residual
5.71e-16 code mass units. Further comparisons must separate
the finite reference resolution from evolution differences
in the two methods.

The two new branches wrote two initial and two final
snapshots and no backups. Their effective inputs are
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_composite_spatial_1766266/mesh32/effective.nml`
and
`/gpfs/kjhan/RAR_QUMOND/runs/fdm_amr_composite_spatial_1766266/mesh128/effective.nml`.

[Grammar 1766280](results/fdm_uniform_projection_1766280/)
measured the finite-resolution difference in the uniform
reference. The 128- and 256-cubed runs used the same 13
accepted gas and wave intervals and deposited their outputs
on the common 128-cubed mesh. The uniform replay matches
the archived HDF5 density fields. The two uniform histories
differ by 0.213 per cent in final force and 0.00255 per cent
in force change on the fine-interface mask, relative to the
uniform 256-cubed final force. The base-128 composite history
still differs by 5.13 per cent in final force and 5.12 per cent
in force change from the finer uniform reference. The remaining
difference therefore belongs to the coupled AMR comparison
and cannot be attributed to the older uniform reference's
resolution at the measured scales. Both uniform runs wrote
only their initial and final projected gas and FDM density
fields. The four files total 134217728 bytes with no full
snapshots and no backups.

### Matched baryonic accelerations for FDM and QUMOND

[rar_zoom_fdm_bends.py](tools/rar_zoom_fdm_bends.py) uses one FDM
snapshot and its DM provenance file. Supply the snapshot and a new JSON
path, --center in box fractions, --normal and --major as disc axes,
--level, --mesh, --radii-kpc and --tolerance-dex. Choose the physical
radii and tolerance before inspecting model predictions. The routine
uses 64 azimuths per ring. Each case records the same baryon map for
the two force laws within the case. No native force enters the fit.

For a base side of N cells, wide doubles the box width, fine halves
the cell width and wide_fine does both. Budget for a largest grid of
(4N)^3 cells. The four grids share an anchor. At each box width the
two reconstructions must conserve mass separately for each component.
Changing the box also changes the included sources and periodic images.

Use the CDM analysis strides and balanced outer minus inner weights
on two disjoint triplets. Require the centre log baryonic accelerations
to agree within the supplied tolerance on all four grids. Retain a
matched pair with a null balanced entry when a nonpositive acceleration
prevents a logarithm. Apply the weights to log median inward accelerations
for the baryons, QUMOND and the combined baryon and FDM source. The
weights remove constant, linear and quadratic trends in log radius.

The gap is the QUMOND bend minus the FDM bend in dex. The interaction
is the fine minus coarse change in the wide box minus the corresponding
change in the base box. A null sign flag indicates a gap within the
floating point allowance on at least one grid. Consistent signs alone
cannot establish force convergence. The four reconstructions share a
snapshot and do not test time stepping or the native AMR resolution.
The synthetic HDF5 test covers a mixed HJM and wave hierarchy. No
rotation curve from an evolved FDM galaxy has been evaluated here.
