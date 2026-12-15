# Group 434 start-epoch comparison

The [first-pass excerpt](displacement_excerpt.txt) preserves the registered
shift from music.log, the effective settings from g434/music.conf, the first
five noise reads and the three CDM displacement maxima from
g434/music.conf_log.txt, and the CAMB metadata from 200/settings.json.
The two directory names are relative to /gpfs/kjhan/RAR_QUMOND/initial_conditions
on Grammar. Job 1746560 uses [revision 95c8bfb](../../tools/lcdm_g434_enclosing_z99.sbatch).
The [earlier audit](../lcdm_g434_enclosing_audit_1596320/README.md) records
the original job's late checksum failure and separate follow-up.

| Maximum reported component in mean dx | z = 49 | z = 99 |
|---|---:|---:|
| x | 13.351467 | 6.817362 |
| y | 15.578405 | 7.954323 |
| z | 18.621846 | 9.507080 |

All three maxima fall to approximately 51% of the later-start values.
Component maxima may occur at different particles. These numbers cannot
measure the local deformation gradient, shell crossing or a gas density
floor. The first pass used the same domain shift and loaded all five noise
files after the restart checksum check. The complete four-pass noise audit
and the paired gas and mode checks are separate tests.

Both CAMB settings files report the same present-day sigma8 of 0.82526065.
Both MUSIC configurations specify 0.825072. Neither equality verifies the
absolute starting power. The [previous base-grid comparison](../lcdm_base_camb_spectra_1578580/README.md)
documents the impact of growth normalization and velocity conversion.

## Within-epoch velocity sign test for the next reader

The [z99 reader](../../tools/lcdm_g434_l12_density_reader.sbatch) checks
the three signed responses to the raw gas density before launching
RAMSES. The [diagnostic](../../tools/lcdm_g434_convergence.py) divides
each gas mode by the signed gas density amplitude and multiplies by
the signed amplitude of the target field. The amplitudes use the square
root of the MUSIC input power, the sign of the corresponding CAMB
transfer and the MUSIC velocity conversion for velocity divergence.
The measured fields are minus the divergence of CDM displacement and
minus the divergences of CDM and gas velocity. The reference grid and
seven frequency bins match the two-epoch parent comparison.

A nonpositive real cross power in any shell stops the reader for review.
A positive cross power alone cannot validate the amplitude, the individual
mode phases, transverse velocities, or the gas field's own absolute sign.
The [synthetic reversal](../../tools/test_g434_convergence.py) flips both
species' velocities at both epochs. The epoch ratio retains unit gain,
while the within-epoch test returns minus one. The running MUSIC job
does not include the reader or this additional diagnostic.

## Baryon output and mean correction log discrepancy

At 16:59:48 KST on December 14 the z99 generator began writing baryon
density. At 17:00:06 all five ic_deltab file sizes matched the z49
files. The [log excerpt](density_log_excerpt.txt) compares the first two
passes, CDM then gas. For the gas the top-grid mean contrast correction
in music.log was 1.67804e-7 at z49 and 7.27299e-8 at z99. Neither value
measures the minimum density or the remaining mean after subtraction.

Do not use the corresponding Grid mean density entries in
g434/music.conf_log.txt. In the recorded [LagMUSIC revision](https://github.com/kjhan0606/lagMUSIC/blob/4b81ae9e4ba550d4fa230b62445b3613bb157147/src/densities.cc#L2596-L2630)
the local path prints a long double sum via std::cout and then passes
the same variable to a %g variadic logger. The latter expects a double.
The mismatch gives undefined behaviour. The subtraction loop uses sum
directly. The local build binary matches the run SHA256
687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415.
The source checkout has a separate transfer plugin change.

The [logging patch](lagmusic_mean_log.patch) switches to %Lg and passes
git apply --unidiff-zero --check against the recorded checkout. No patch was applied
to the existing generator. A future build should compare both messages
and the saved base-grid mean. File lengths alone cannot verify the data.

## Direct check of the saved baryon mean

For the single-rank non-LLA path, the recorded generator source coarsens
the hierarchy, adds the refinement mask and subtracts the base-grid mean
before writing the baryon contrast. The next z99 reader records
gas_zero_mode in density_velocity.json during the parent Fourier read.
Only the complete periodic level-8 array has a zero-mean requirement.
Applying the same requirement to a refined patch or to the marked cells
would remove genuine large-scale overdensity.

The [reader](../../tools/lcdm_g434_mode_pairs.py) accumulates the signed
mean in binary64 and computes the mean of half the upward binary32
spacing of each absolute sample. The latter bounds the mean error from
one rounding to nearest, using the larger interval at powers of two.
The acceptance tolerance adds 1e-12 in density contrast as a numerical
allowance for arithmetic. An excess triggers review before RAMSES.
A passing mean cannot test local gas positivity, density power or
the phase of any nonzero mode. The [synthetic tests](../../tools/test_g434_mode_pairs.py)
include an uncompensated 7.27299e-8 offset and a zero-mean input with
nonzero residual from output rounding. The current MUSIC job predates
this check.

## Completed paired initial conditions and reader preflight

Grammar [job 1746560](measured/accounting.txt) finished in 55 min 25 s.
The run used 32,554,248,601 bytes before the final manifest and wrote no
RAMSES snapshots. All five noise files had four reads per epoch. The
refinement masks matched after excluding the start scale factor.

| Raw level-12 sample | z49 | z99 |
|---|---:|---:|
| Marked cells | 54,186,424 | 54,186,424 |
| Marked cells with nonpositive gas density | 34 | 0 |
| Marked cells below 10% of background | 320 | 0 |
| Minimum marked gas contrast | −1.394526 | −0.613503 |
| Traced cells with nonpositive gas density | 0 | 0 |
| Traced cells below 10% of background | 22 | 0 |
| Minimum traced gas contrast | −0.978576 | −0.429214 |

All 34 nonpositive marked cells at z49 lay outside the 8,994,816 traced
children. The 22 positive subthreshold cells within the trace occupied
nine parent cells. At z99 no raw cells fell below the threshold in any
of the five full arrays. [Trace transitions](measured/trace_density.json)
and [z49](measured/geometry_z49.json) and [z99](measured/geometry_z99.json)
geometry reports preserve the distinct samples.

The [parent response](measured/parent_mode_pairs.json) has correlations
above 0.99994 for both predictors. The [128 cubed window](measured/fine_mode_pairs.json)
has coherence above 0.99998 for the measured fields in all seven bands.
A single tapered window cannot verify absolute power throughout the zoom.

Grammar reader 1746923 started with the [effective settings](reader_1746923/effective.nml)
and [output policy](reader_1746923/output_policy.txt) at revision
b76db7dde7c3522147f5824057e471551870080e. The inherited template comment
mentions z49. The GRAFIC header supplies the epoch. The [preflight](reader_1746923/density_velocity.json)
measured a mean gas contrast of 1.54e-13 over 16,777,216 cells against
a tolerance of 2.07e-9. All signed cross powers were positive. The
preflight precedes RAMSES initialization and cannot measure leaf corrections.

## Completed lagRamses initialization

[Grammar job 1746923](reader_1746923/accounting.txt) finished in 21 min
47 s with exit 0:0. The code read a = 0.01, checked the baryon fraction
and completed the FFTW base solve and fine multigrid. The first coarse
step included eight fine steps and reached a printed a = 0.01108.
The [run](reader_1746923/COMPLETE) produced no snapshots or backups.
The original log is gzip compressed. Decompress before checking the
[artifact hashes](reader_1746923/artifacts.sha256).

The [final initialization pass](reader_1746923/reader_density_check.json)
had 56,748,992 level-12 leaf cells, a distinct population from the
54,186,424 marked cells. The minimum level-12 contrast was −0.61350310
in both the full input and the reader to eight decimal places.
All five levels had zero nonpositive leaf densities, zero positive
subthreshold leaves and zero added mass. The
[density summary](reader_1746923/density_floor_summary.json) records
no nonfinite detections across initialization passes. These checks
support the z99 start for further testing. They do not measure final
particle membership, force convergence or feedback sensitivity.

The build used [update_time.f90](https://github.com/kjhan0606/LagRamses/blob/cf884fa/patch/cuRamses/update_time.f90#L320).
The fine-step format 779 prints potential energy under Ekin_tot and
kinetic energy under Epop_tot. Read the main-step line instead. At step
one the potential, kinetic and internal energies were −1.74e-8, 1.13e-8
and 4.42e-12 in code units. One coarse step cannot establish long-term
conservation. Cooling, enrichment, star formation and AGN were off.

## Keeping the refinement mask out of the metal abundance

In the [input manifest](reader_1746923/selected_inputs.sha256) verified by
job 1746923, ic_pvar_00001 has the same SHA-256 as ic_refmap on each
of levels 8 through 12. The finest [input extrema](measured/geometry_z99.json)
are zero and one. The original reader had metals disabled. Enabling
metals with the same directory links would interpret this mask as a
metal mass fraction. At unit mask value the scalar cooling conversion
would give 50 times solar under the 0.02 convention.

The [reader](../../tools/lcdm_g434_l12_density_reader.sbatch) now has a
separate `--enclosing-z99-metal` mode for IC job 1746560. It retains the
fixed refinement map, checks all 60 original input hashes and creates
[new links](../../tools/lcdm_g434_metal_layout.py) in a fresh directory.
Only the passive filename changes to ic_pvar_00013. The original files
are untouched. With five hydro variables, zero extra energy variables,
no delayed cooling, virial scalar or ATON, total metals occupy slot 6,
the eleven element slots start at 7 and the tracer goes to 18.
Require the matching solver indices and file reads on every level.
Do not reuse this layout if an extra scalar consumes the spare slot.

In [the pinned initialization](https://github.com/kjhan0606/LagRamses/blob/d6a7f13/patch/lagRamses/init_flow_fine.f90#L430-L445),
the absent first passive file selects the 1e-50 metal fraction default,
overwriting the earlier z_ave assignment. This is a source-level expectation.
The check cannot establish the stored abundance or metal conservation.
The proposed initial step includes equilibrium cooling and heating with
no stellar or AGN sources. The density comparison still refers to the
adiabatic reader. A comparison of thermal changes requires the separate
thermal control. Neither comparison establishes enrichment by stars.

### Matched scalar and cooling measurements

Use the same committed runner for both initial steps. Run
`--enclosing-z99-thermal REV 1746560` first. After reviewing that job,
the metal mode takes `--enclosing-z99-metal REV 1746560 THERMAL_JOB_ID`.
Each job requires separate authorization. Both modes enable the existing
MPI global inventory around the level-8 cooling call. The [comparison](../../tools/lcdm_g434_metal_pair.py)
checks the gas and tracer masses across runs to relative tolerance 1e-10.
It requires a mass-weighted metal fraction of 1e-50 within relative
tolerance 1e-6 in the metal run. These are diagnostic tolerances for
global sums. The inventory integrates all levels at this stage, after
finer updates may have occurred. It cannot exclude local redistribution.

The control uses the default z_ave of zero. In the other run, the metal
field starts at a negligible abundance and the tracer changes slot.
Treat this as a check for unintended thermal changes. It cannot establish
cooling sensitivity at finite enrichment. The runner checks matching
executables, input hashes, density initialization, printed fine-step
clocks, and the ordered cooling records including time, expansion factor,
energy unit and leaf update counts. The solver does not print per-level
dt in the cooling records. Matching printed clocks cannot establish
bitwise equality of every internal timestep.

In scalar_inventory.json the differences use the metal run minus the
control. Convert each call with its own energy unit before summing in
erg. Keep separate positive and negative source magnitudes, their signed
net and the actual committed change. The global energy difference across
the base cooling call includes any subsequent corrections within the
call. The committed-energy diagnostic precedes those corrections.

### CDM inventory for the paired runs

In the [adiabatic log](reader_1746923/run.log.gz) the eight rank counts
sum to 75,559,226 particles. The independently recorded
[leaf counts](reader_1746923/reader_density_check.json) give the same
total across levels 8 through 12. These counts cover the entire zoom
domain. They do not measure the number bound to Group 434 at late times.

The hydro branch of [the GRAFIC reader](https://github.com/kjhan0606/LagRamses/blob/d6a7f13/patch/lagRamses/init_part.f90#L529-L551)
creates one CDM particle for each initial leaf with mass equal to the
cell volume times 1 − Ωb/Ωm. The unit box therefore fixes the total CDM
mass from the [archived input](reader_1746923/effective.nml). The
[paired checker](../../tools/lcdm_g434_metal_pair.py) requires all eight
rank counts and the expected particle total, but permits redistribution
among ranks. At base cooling it checks the global CDM count and mass
(relative tolerance 1e-8), requires zero stellar and sink counts and
masses, zero other particle mass and zero duplicate or invalid list
entries. All particle totals must remain unchanged across that call.
The comparison also checks the CDM masses across runs at 1e-10 relative
tolerance. These aggregate checks cannot identify exchanged particle
IDs. A failure requires checking list synchronization at the diagnostic
stage before attributing the discrepancy to physical mass loss.

Only the initial count comparison uses completed Group 434 output here.
The cooling-stage particle checks have been exercised on synthetic
inventories and await the paired runs.

### From the parent mass to disc sampling

The [parent selection](../lcdm_photometric_zoom_1578501/shortlist.csv)
gives Group 434 a mass of 1.6151 × 10¹¹ solar masses. The
[resolution budget](../lcdm_photometric_l12_inputs_1578517/README.md)
predicts 5.47 million CDM particles inside R200c at level 12 and
0.684 million at level 11 assuming the same halo mass, cosmic CDM
fraction and complete fine coverage. The later switch to a z=99
start retains this nominal mass resolution. Neither the parent mass
nor the initial particle counts measure the evolved disc.

For a late snapshot, give [the particle inventory](../../tools/lcdm_zoom_halo_particles.py)
the measured halo centre, epoch, R200c and finest CDM mass in code units.
To check local sampling add all three options `--annulus-edges-kpc`,
`--disc-normal` and `--half-height-kpc`. Use the same centre and disc
normal as the [force samples](../../tools/rar_zoom_ring_forces.py).
Specify the physical bin edges and thickness before inspecting the
model differences. Each annulus includes its inner edge and excludes
its outer edge. Both slab faces are included. The centre must be
excluded with a positive inner edge if a star lies on the axis.

For each annulus the report gives the coarse CDM mass fraction, star
count, stellar mass, effective count N_eff = (Σm)² / Σm² and the
normalized stellar dipole |Σm exp(iφ)| / Σm. For independent uniform
azimuths at fixed masses the cross terms average to zero, so the RMS
dipole is 1 / √N_eff. This reference does not include correlations
between star particles, centring errors or physical spiral structure.
It is neither a significance threshold nor a measurement of gas
streaming. Empty stellar bins retain null diagnostics. Measure force
convergence separately at each science radius. The [synthetic checks](../../tools/test_zoom_disc_particles.py)
exercise periodic wrapping, inclination, unequal masses, angular
cancellation, slab selection and chunk boundaries.

### Matched RAR measurements after the force solves

For a fixed stellar and gas distribution, sample six distinct snapshots
using [the ring reader](../../tools/rar_zoom_ring_forces.py). Pass the
resulting JSON pairs in coarse, fine order to
[rar_zoom_matched_rar.py](../../tools/rar_zoom_matched_rar.py) with
`--baryon` for Newtonian baryons, `--qumond` for the field solution,
and `--halo` for the total Newtonian field with CDM. Supply a new output
JSON path. Verify the mass maps, gravity switches and halo provenance
against the solve inputs separately. Ring geometry and report hashes
cannot establish that the baryons were identical. Independently evolved
galaxies generally require separate baryon maps.

At each midplane radius let B be the median inward acceleration from
Newtonian baryons. Use the descriptive reference F(B) = B / [1 −
exp(−√(B/g†))], with g† = 1.2 × 10⁻¹⁰ m s⁻². The residual for model M
is log₁₀[g_M/F(B)]. The measured field g_M comes from the simulation.
The same logarithmic radial interpolation used by the pilot measures
a local bend in this residual. A radius-independent multiplicative
change in g_M shifts the residual while leaving the bend unchanged.

Cross the two resolutions of each total field with both resolutions of
B, keeping the chosen mesh fixed throughout a radial triplet. The
QUMOND minus halo difference cancels F(B) at each radius. Its four
resolution combinations therefore vary the two total fields only.
The code cross-checks that difference against the direct force contrast.
The spread describes mesh sensitivity and has no confidence level.
Check the centre overlap and cell width flags before interpreting sign
persistence. Nonpositive inward forces remain signed in the output and
invalidate the corresponding logarithms. Off-plane samples are counted
and excluded. These are gravitational circular-force diagnostics.
Comparison to observed gas rotation still requires kinematic modelling.

The [tests](../../../tests/test_zoom_matched_rar.py) use synthetic profiles
and harmonic fields stored in miniature HDF5 meshes. No late Group 434
galaxy or measured RAR follows from these tests.

### Rotation of the simulated gas

Use `--ideal-gas-systemic-kms VX VY VZ` on the ring reader with the
galaxy's Cartesian peculiar velocity and at least three increasing
radii. Verify the build uses Euler gas with kinetic and thermal energy
only. The reader rejects marked MHD, cosmic ray and live dust energy
layouts. The header alone cannot exclude all additional energy terms.
The [gas analysis](../../tools/rar_zoom_gas_rotation.py) reads density,
momentum and total energy from the same leaves as gravity. Thermal energy
is reconstructed in the simulation frame before subtracting bulk motion.

Let brackets denote an equal-angle average at fixed R and height, and
a tilde denote density weighting. With inward acceleration positive the
diagnostic reports G = R times the density-weighted inward acceleration,
U = squared mean azimuthal speed (density weighted before squaring),
A = density-weighted azimuthal velocity variance and
T = −R d⟨P⟩/dR / ⟨ρ⟩. All four quantities have units of squared velocity.
The remainder G − U − A − T includes any neglected acceleration terms,
departures from equilibrium and sampling errors. Its value alone cannot
identify radial flows. Signed radial and vertical means and the radial
RMS are recorded separately. The thermal gradient uses an uneven
three-point stencil and is omitted at the boundaries.

The midplane triplets compare bends in log(G/R) and log(U/R) with the
same radial weights. Zero or reversing rotation invalidates that
comparison. This density-weighted gravity statistic differs from the
median used in the force-only RAR. The calculation includes every
sampled gas phase without an H I selection, viewing geometry, beam
convolution or spectral response. The [synthetic tests](../../../tests/test_zoom_gas_rotation.py)
check bulk motion, thermal support, asymmetric gas weights, sign
reversals and the response to an imposed velocity dip.

### Do the three radii sample different AMR leaves?

The [ring reader](../../tools/rar_zoom_ring_forces.py) records
`radial_support` for every triplet at each height. The leaf identity
combines AMR level and row within that level. For each line of constant
azimuth count whether all three radii occupy distinct leaves. Separately
count the unique leaves shared by each pair of rings at any angles and
the number of middle-ring samples falling in a leaf also used by either
flank. The latter includes repeated hits. A ring can share a cell with
another ring at a different angle even if every radial line visits three
distinct cells.

Check these counts alongside the cell widths, centre overlap and force
changes. A common leaf supplies one stored acceleration vector. Projecting
that vector in different directions can give different radial components
without resolving a radial gradient. Disjoint cells alone do not imply
independent force errors or convergence. The gas bend inherits the same
midplane geometry. The matched RAR report retains separate counts for
each of the six solves. Legacy reports without leaf identities give
null support. Resample their original snapshots to measure overlap.

In the [synthetic HDF5 test](../../../tests/test_rar_zoom_force_convergence.py)
four directions sample 2.125, 2.375 and 2.625 kpc in an 8 kpc box.
At 1 kpc cell width all four directions reuse a leaf across the three
radii. At 0.25 kpc all three sets are disjoint. Neither mesh samples the
centre leaf on those rings. This example tests the measurement only.

### Radial momentum transport and the bend in gas rotation

Use the same ideal-gas option with at least five increasing radii and
three heights bracketing the midplane to obtain an interior triplet.
Include zero explicitly among the heights. For a stride greater than
one, include an extra radius beyond each end of the selected triplet.
The derivatives at each point use its immediate neighbours. Inspect
the radial and vertical leaf counts at these positions before interpreting
the gradients. The vertical stencil lists heights in increasing order
and the count of azimuths hitting three distinct leaves. Neither higher
sampling density nor distinct leaf addresses alone establishes accuracy.

Write ρ̄ for the azimuthal mean density. In a cylindrical frame the
radial component of the conservative Euler equation contains the
geometric term −⟨ρ vφ²⟩/R. Averaging over a complete circle removes the
periodic azimuthal derivative. Moving the remaining spatial flux
derivatives to the rotation side and multiplying by R/ρ̄ gives the
following signed contributions in (km/s)².

- D_R = −∂(R ⟨ρ v_R²⟩)/∂R / ρ̄
- D_z = −R ∂⟨ρ v_R v_z⟩/∂z / ρ̄
- S = U + A + T + D_R + D_z

The [reader](../../tools/rar_zoom_gas_rotation.py) forms the products
before averaging and takes derivatives before dividing by density.
It uses physical distances and peculiar velocities relative to the
supplied bulk motion. It reports G − S separately from G − U − A − T.
Missing interior neighbours leave the affected derivative and S null.
For positive S and G the midplane output compares the bend of log(S/R)
to that of log(G/R) even when the signed rotation reverses. The
streaming comparison still requires a consistent rotation direction.

This is a spatial diagnostic from one snapshot. In a fixed inertial
frame with physical velocities, no sources and consistent gravity,
the continuum remainder would be −R ∂⟨ρ v_R⟩/∂t / ρ̄. Here cosmological
expansion, frame acceleration, feedback, sampling and discretization
also affect the remainder. These are sampled cell quantities, not the
time-integrated numerical fluxes through AMR faces. S is not an
observational estimator of the circular speed.

The [synthetic test](../../../tests/test_zoom_gas_rotation.py) sets
ρ proportional to R, v_R = ±2 and v_z = ±(z + z²) with matching signs,
using kpc and km/s as numerical units. Both mean velocities vanish.
At z = 0 the flux terms are −8 and −2R in squared speed units. The
prescribed inward force balances the full spatial sum. The test
recovers its bend on unequal spacings and checks missing gradients.
It uses no evolved Group 434 gas.

### Explicit primordial hydrogen and helium

The archived reader 1746923 selected legacy feedback. In
[the pinned source](https://github.com/kjhan0606/LagRamses/blob/d6a7f13/patch/lagRamses/init_flow_fine.f90#L126-L168)
the legacy branch discovers the H and He indices from the yield table.
Without that table both indices remain −1. The default 0.76 and 0.24
assignments then cannot initialize the two fields. This observation
concerns passive element storage. It does not establish an error in
the equilibrium cooling tables or the adiabatic reader.

After a verified thermal control, the optional reader invocation
`--enclosing-z99-primordial REV 1746560 THERMAL_JOB_ID` uses the metal
settings and supplies explicit H and He fractions. The slot order
follows the native eleven-element convention for this diagnostic.
Separate authorization is required for this job. The metal-only
control remains available. Compare against that control as well to
isolate the effect of supplying H and He from that of enabling metals.

The [layout tool](../../tools/lcdm_g434_metal_layout.py) copies the
48-byte extended header payload and both record markers from each
verified refinement map. It writes single-precision constant planes
to passive files 2 and 3 in new run directories only. The five source
file sizes on Grammar imply 1,363,494,480 additional bytes for both
species together. No snapshots or backups are scheduled. The mask
remains in passive file 13. The runner checks the ten file hashes
before and after execution and the read sequence on each level.

The [inventory](../../tools/lcdm_g434_metal_pair.py) reports gas-normalized
integrals for slots 7 through 17 in both metal modes. In primordial
mode it checks H and He to relative tolerance 1e-6 and requires the
other nine absolute fractions to be at most 1e-40. The total metal
floor in slot 6 is tracked separately. These global checks cannot
prove cellwise composition or enrichment. Synthetic tests cover file
layout, repeated reads, swapped species, unexpected heavy elements and
changed abundances. No primordial reader result is available yet.

### Separating the metal switch from explicit element initialization

Once the three zero-dump readers have completed, verify the inputs and
artifacts in each run directory before comparing their logs. From the
repository root on a Grammar allocation, set THERMAL, METAL and PRIMORDIAL
to the three absolute run directories from the same z=99 source.

```bash
for run in "$THERMAL" "$METAL" "$PRIMORDIAL"; do
    (cd "$run" && sha256sum -c --status inputs.sha256 &&
        sha256sum -c --status artifacts.sha256) || exit 1
done
python3 -B provenance/tools/lcdm_g434_metal_pair.py \
    "$PRIMORDIAL" "$THERMAL" --primordial --metal-control "$METAL"
```

The comparison reports heating, cooling, net source and stored energy
changes in erg for each matched call, by AMR level and summed over calls.
The metal switch compares the metal floor and relocated mask against the
thermal control. The explicit H and He comparison holds that layout fixed
and requires negligible element mass in the metal control. It subtracts
the two metal runs directly at each call to avoid rounding away a small
difference against a large common reference. The combined comparison
includes both changes. All three use the same density initialization,
solver payload and time history. These are cumulative increments across
updates, including repeated visits to fine cells. A null response would
only constrain this initial cooling interval at the reader metal floor.
It would leave enrichment by stars and the AGN response untested.

### Following initial CDM mass classes into a late snapshot

For the Group 434 zoom pass `--ic-reader` with the path to
[reader_1746923](reader_1746923/) to the particle inventory. This option
assumes a complete periodic hydro snapshot with one conserved CDM particle
per initial leaf and no particle splitting or merging. The archived leaf
counts in order from level 8 to 12 are 16,736,572, 136,722, 432,708,
1,504,232 and 56,748,992. Their volumes sum to one box. The last count
covers the entire fine region at initialization. It cannot establish
whether the evolved halo meets the target of one million fine particles.

The tool infers each original mass from (1 − Ωb/Ωm) 8⁻ᴸ in code units.
It verifies the supplied finest mass and matches CDM masses to these
classes within a relative tolerance of 1e-5. It requires the full
snapshot to reproduce every class count. In `cdm_initial_classes`,
columns of `sphere_counts` follow the initial levels, independent of
later mesh refinement. Rows follow `sphere_radii_kpc` at one, two and
three times R200c followed by the requested science radii. Use the
inner rows to locate coarse interlopers even if the fine count meets
the halo target. Matching counts alone cannot verify particle identity,
the centre, the epoch of the original phases or force convergence.
The [tests](../../tools/test_zoom_disc_particles.py) use the archived
initial counts and a synthetic late snapshot. No evolved Group 434
membership measurement has been made.

### Reconstructing three fixed fields from one hydro snapshot

The [cutout analysis](../../tools/rar_zoom_source.py) takes a periodic
cosmological lagRamses HDF5 snapshot, a new output JSON path, a centre in
unit-box coordinates, a disc normal, an in-plane major axis, physical
radii in kpc, a target level and an even mesh size. The physical pitch is
the physical parent box width divided by two to the target level. The
cutout centre rounds to a cell boundary. The force samples retain the
original centre, including any fractional displacement. The cube follows
the simulation axes. Run the calculation on Grammar with memory sized
for the full uniform FFT arrays. The output retains ring samples only.

The source uses one conserved gas density per leaf. Fine leaves sum
into the target cells and coarse leaves supply piecewise constant
density to the intersecting volume. A cell coverage check requires
one target volume in each cell. Gas density already includes metals.
For particles, select centres inside the cutout and use periodic
cloud-in-cell assignment in the target cube. Stellar particles supply
current mass. The physical sink table supplies black hole masses and
positions. Omit type 2 sampling clouds even when the stored masses are
positive. The [native writer](../../../patch/lagRamses/backup_hdf5.f90)
stores the physical bodies separately. CDM has a separate mass cube.
The inventory records the mass of each selected component in solar
masses and the number of excluded proxies in the whole snapshot.

The Newtonian baryon and QUMOND calculations share one source array.
The third solve adds the sampled CDM to the baryons under Newtonian
gravity. Each periodic solve removes the mean source. The QUMOND solver
uses the full phantom density equation with zero imposed external
field. At each azimuth subtract the acceleration at the disc centre
before projecting the force inward. Record the signed values in SI
units and the ring median.

This calculation isolates a prescribed mass distribution at one epoch.
The periodic cutout omits exterior sources and changes the boundary
condition, particle assignment and force stencil relative to the live
AMR run. Repeat at fixed cell size with a larger cube and at fixed cube
size with a smaller cell. Compare the reconstructed total Newtonian
force against the parent simulation before interpreting the model gap.
A small FFT pitch cannot restore lost hydrodynamic structure. The
[synthetic tests](../../../tests/test_rar_zoom_source.py) cover mixed
levels, periodic seams, gas volume, stellar and sink masses, exclusion
of CDM from both baryonic fields and the absolute acceleration of a
single discrete mode. No evolved Group 434 snapshot enters the tests.

### Matched cutout and native force check

Run [the comparison](../../tools/rar_zoom_cutout_compare.py) with the
same arguments as the source extraction tool on a verified Newtonian
hydro snapshot with CDM and saved gravity. Use at least three radii and
a base mesh no wider than half the parent box. Budget memory for twice
the input mesh along each axis. The wider cube doubles the side length at
fixed pitch. The finer cube halves the pitch at fixed boundaries and
checks every component mass. Both use the original coarse anchor.

The native measurement uses the containing leaf at each position,
including the centre. The reconstructed fields use trilinear sampling.
The angular RMS and peak absolute deviations therefore include sampling
differences. Inspect centre hits, shared leaves and native cell widths.
For strides 1, 2 and 4, subtract the line through the flanking log
accelerations in log radius from the middle log acceleration. The gap is
the QUMOND contrast minus the reconstructed total Newtonian contrast.
The two shifts are changes in this gap relative to the base cube.
The sign flag requires agreement across all three cubes and all three
substitutions of native gravity for reconstructed total gravity.
A nonpositive median invalidates the affected log contrast. Inspect
the smallest absolute gap in dex even when signs agree. Tiny gaps can
retain their sign by chance. The sign flag measures neither significance
nor convergence of the underlying hydrodynamic simulation. Verify the
parent gravity law separately from the run record.

### Passive inputs during mesh construction

The [reader log](reader_1746923/run.log.gz) records five sweeps ending
at progressively finer levels from 8 through 12. Each sweep reads
passive fields from the finest active level down to level 8. The 15
level visits contain 195 decisions for the 13 passive slots. The
adiabatic run read the refinement tracer in slot 6 on every visit
and used defaults for the remaining slots. The same audit passed
on the original GPFS log of job 1746923.

The [layout check](../../tools/lcdm_g434_metal_layout.py) now compares
every read and missing-file message in order for the fixed z99 reader.
Counting mask reads relative to another passive field can miss a whole
absent visit. Metal runs must read the tracer in slot 18 and use the
metal default in slot 6. Only the explicit primordial case reads
hydrogen and helium in slots 7 and 8. Synthetic log substitutions test
both layouts and failures from missing visits. These checks establish
the input path only. The cooling inventories must still verify the
integrated tracer and composition. Neither test proves cell-by-cell
preservation after advection.

### Energy accounting for the z99 thermal reader

The [adiabatic reader log](reader_1746923/run.log.gz) records
75,559,226 initial leaves and 86,543,087 leaves at the next grid
report. Each level contributes eight times the grid count minus the
grid count on the next finer level. The initial count sets the CDM
particle check. Neither report measures the mesh at cooling time.

For solver d6a7f13 the global inventory brackets level 8 cooling alone.
The level 8 to 12 hierarchy gives 1, 1, 2, 4 and 8 cooling calls
respectively. After checking the full visit order, use the last five
calls (12 through 8) to count active leaves on each level. No further
refinement intervenes. Require the leaves to fill the unit box and
their total to match both global inventories. Matching counts alone
cannot establish cell identity across runs.

Compare the global gas energy change with accepted updates on the
active level 8 leaves. The earlier fine updates already contribute to
the inventory before level 8 cooling. The check uses the accepted update,
not the requested heating minus cooling. Momentum, gas mass, passive
masses and particle inventories must remain unchanged across the call.

The [paired report](../../tools/lcdm_g434_metal_pair.py) matches the
step, expansion factor and leaf count. The diagnostic allowance is
2 gamma times the sum of the two positive global energies, with
gamma = n u / (1 − n u), n = leaf count + 16 and u = 2^−53.
This conservative floating point estimate assumes nonnegative total
cell energies and a unit box with dyadic cell volumes. The allowance
covers two global sums and a signed sum of cell increments whose
absolute sum cannot exceed the sum of both inventories. A smaller
accepted signal cannot be resolved independently by subtraction.
The allowance does not measure physical accuracy or temporal convergence.
Only synthetic records have tested this energy comparison so far.

### Cooling clocks and physical units

The z99 thermal reader checks the eight fine intervals in the new run's
own log. In solver d6a7f13, patch/cuRamses/update_time.f90 prints the
clock before advancing. The next printed clock therefore gives the end
of each level 12 cooling interval. Parent calls share the last child
endpoint before the next advance. The comparison uses the printed
precision for the fine clock and full diagnostic precision for shared
endpoints. All 16 calls must belong to coarse step zero.

For box length L in comoving Mpc/h, patch/cuRamses/units.f90 gives a
velocity unit of 1e7 L/a cm/s. The box mass M in grams is independent
of expansion. Each reported energy unit must agree with M (1e7 L/a)^2
to relative error below 1e-5, allowing for the rounded Group 434
cosmology header. The thermal_pair.json clock_audit entry records the
largest discrepancy. The regression test combines archived adiabatic
clocks from 1746923 with synthetic cooling calls. Actual thermal
validation still requires the separate cooling run.

### Independent baryon budget at the first base cooling call

The inventory now records `gas_mass_audit` in `scalar_inventory.json`.
The L8 GRAFIC mean density contrast covers all 16,777,216 parent
cells. The reader retains 16,736,572 leaves at L8, so the refined
region replaces 40,644 parent cells. For a conservative lower bound,
subtract the largest L8 density contrast times the replaced volume
fraction from the full mean. Add the minimum contrast of each finer
input patch times the total volume of the corresponding leaves.
Exchange minima and maxima for the upper bound. The leaf volumes
must sum to one. Multiply one plus each bound by the GRAFIC baryon
fraction to obtain the initial gas mass interval in code units.

The archived regression places both limits within 0.4 per cent of
the cosmic baryon budget for the box. The construction uses the
verified unit growth factor and absence of initial gas floors.
No identification of mask pixels with actual AMR leaves is needed.
The interval bounds the initial density prescription, without a
separate allowance for floating-point summation or later dynamics.

The inventory precedes L8 cooling and follows the fine substeps.
Record the minimum absolute distance from the inventory mass to the
initial interval. A nonzero distance calls for checking the IC
normalization, AMR transport and rounding. A zero distance leaves
smaller changes unresolved. The direct before–after check across
the base cooling call still requires identical gas masses.

### Staged GRAFIC header checks

The z99 reader now saves `header_audit.json` before launching the
solver. The [header check](../../tools/lcdm_g434_headers.py) compares
all 12 staged fields per level, or 14 for the explicit H and He
variant. Check the file length, extended header, redshift, cell size,
physical box size, cosmological parameters, passive field names,
parent-cell alignment and nesting of all five rectangular patches.
The original field digests remain necessary for payload integrity.
The read-only check passed on the staged 1746923 control. The finest
patch spans [1810,2298) × [1698,2374) × [1850,2242) in level-12 cells.

The thermal reader leaves `scalar_inventory.json` available and exits
with a failure marker if the base cooling inventory lies outside the
initial mass interval. The composition comparison checks the thermal
control before staging new fields. Treat an outlier as a reason to
inspect the fine evolution and mass normalization. The interval alone
cannot attribute an excursion to any particular solver operation.

### AMR dependence of the cooling duration

The first coarse step of **adiabatic** reader 1746923 spans eight
level-12 intervals. Applying the cooling clock from d6a7f13 to the
archived fine steps gives the following conditional durations.

| Level | Intervals | Cumulative endpoint duration (Myr, bounds rounded outwards) |
| --- | ---: | ---: |
| 8, 9 | 1 each | 3.1655–3.1727 |
| 10 | 2 | 3.0095–3.0165 |
| 11 | 4 | 2.9324–2.9393 |
| 12 | 8 | 2.8968–2.9037 |

In patch/cuRamses/amr_step.jaehyun.f90 each parent receives the sum
of the child steps before cooling. The two lowest levels share one
step. cooling_fine.kjhan.f90 uses dtnew times scale_t, with scale_t
equal to a²/H0 at the end of each call. Under expansion the coarser
quadrature assigns a larger weight to early portions of the same
interval. The ratio of the level-8 and level-12 durations lies between
1.0901 and 1.0953 allowing for print precision. The time unit follows
units.f90, including 3.08e24 cm per Mpc.

The [clock audit](../../tools/lcdm_g434_thermal_pair.py) propagates
the rounding intervals of the fine steps through the printed times.
Only the first eight dt entries apply. The ninth time supplies the
last endpoint. The duration bounds use independent rounding intervals
for positive dt and a. A thermal run may choose different steps, so
thermal_pair.json records the range from the actual run under
clock_audit.duration_bounds. The calculation estimates a quadrature
difference across levels. The result does not measure a cooling energy
error or track an individual fluid element through refinement.
Compare the same physical interval at reduced timesteps before
interpreting level-dependent energy differences.

### Independent proper-time reference for the same first step

The two printed time coordinates and the sum of the fine steps constrain
the elapsed supercomoving time to 1.7816–1.7818. For the flat matter and
Lambda terms in d6a7f13 patch/cuRamses/init_time.f90, let u = 1/sqrt(a).
Then du/dtau = −sqrt(Omega_m + Omega_Lambda a³)/2. Bounding the magnitude
of the derivative at a = 0 and 0.02 brackets u by two straight lines.
Both lines keep a below 0.02 for the whole step. Integrating u⁻⁴ along
the two lines gives bounds on H0 times the proper duration. The initial
scale factor has the 1e-7 relative tolerance of the GRAFIC header check.

For 1746923 the resulting duration is 2.8627–2.8632 Myr in solver units.
The predicted final a of 0.01108023–0.01108039 agrees with the printed
0.01108. The table gives fractional duration errors in per cent, rounded
outwards, with the same time intervals for both formulas.

| Level | Endpoint rule (%) | Trial trapezoid on a² (%) |
| --- | ---: | ---: |
| 8, 9 | +10.56 to +10.83 | +0.30 to +0.56 |
| 10 | +5.11 to +5.37 | −0.02 to +0.24 |
| 11 | +2.42 to +2.68 | −0.15 to +0.11 |
| 12 | +1.17 to +1.43 | −0.11 to +0.15 |

The bounds account for printed precision and the expansion bracket.
The sign of the fine trapezoid discrepancy remains unresolved at the
printed precision. The trial changes only the quadrature in the log
analysis. The solver remains unchanged. Neither column measures the
temperature or energy error of an evolving gas. A comparison at fixed
final scale factor should track the thermal increments separately from
the conversion of the timestep. The regression independently integrates
d tau/da and checks the analytic cosmic age difference at four endpoints.

### Optional integrated clock in the native cooling source

The existing QUMOND stellar age check covers SSP ages. Gas cooling has
a separate duration. In a new build, RAR_COOLING_FRW_INTEGRAL=1 selects
the integral of a² over [t−dtnew(level), t] for original cosmological
cooling without dust, delayed cooling, RT or external chemistry. Leave
the variable unset or set to 0 for the historical endpoint duration.
The pinned d6a7f13 executable predates the switch. Setting the variable
with the pinned executable cannot exercise the new code.

The integrator follows update_time across every enclosed FRW knot.
Each linear segment contributes Δτ (a_left² + a_left a_right + a_right²)/3.
The result uses scale_t/aexp² to convert to seconds. The integral is
additive across nested calls even for unequal substeps. The approximation
of a by the tabulated interpolant remains. Density, temperature, background
rates, gravity and the gas integrator retain the existing time centering.
The change alone cannot establish second-order thermal evolution.

With RAR_COOLING_LEVEL_SUMMARY=1 require a RAR_FRW_CLOCK record for every
integrated call, including the duration in seconds and the historical
endpoint value. The [native dispatch test](../../../tests/test_rar_frw_clock.py)
uses mock modules and a replacement cell body, retaining the actual
clock choice, threaded argument passing and integrator. Three unequal
visits reproduce the parent integral and a separate Simpson estimate.
The complete MPI solver, actual thermal energy response and timestep
convergence still require matched runs with an isolated new build.

### Matched clock build and reader protocol

Use lcdm_g434_clock_build.sbatch with the full runner revision on Grammar.
The isolated checkout uses reader d6a7f13 and replaces only
patch/cuRamses/cooling_fine.kjhan.f90 with the file from 423a03b.
The old binary lacks the clock switch. Later revisions also changed
the initial cell mapping, so the baseline reader stays fixed here.
The build stores applied.patch, both revisions and the binary checksum
under builds/g434_clock_JOB. Successful compilation alone establishes
no numerical result.

For each separately authorized first-step run, pass the following
arguments to lcdm_g434_l12_density_reader.sbatch on Grammar.

    --clock-endpoint FULL_READER_SCRIPT_REVISION 1746560 BUILD_JOB BINARY_SHA256
    --clock-integrated FULL_READER_SCRIPT_REVISION 1746560 BUILD_JOB BINARY_SHA256

Use the same build, digest and script revision for both. Both modes
request zero snapshots and backups. Keep the effective namelists and
selected input digests identical. Both runs use metal-free equilibrium
cooling with no stars, AGN, dust or radiation transport. The integrated
case must have 16 clock receipts at the matching thermal endpoints.
Each fine integral must lie between the two endpoint estimates.
Each parent must reproduce the sum of the corresponding fine durations.
The control must have no integrated receipts. Inspect the independent
Friedmann discrepancy under clock_audit.native_clock in thermal_pair.json.
Compare energy only after checking identical time and leaf histories.
No physical cooling comparison has been established by synthetic tests.

### Comparing the clock experiments

Run the [paired analysis](../../tools/lcdm_g434_clock_pair.py) with
the endpoint directory first and the integrated directory second.
Both reader jobs must use the same analysis code. The integrated
report supplies the per-call duration ratios. The comparison
verifies the relevant input and output hashes and requires matching
initial densities, solver, IC selections, configuration, fine intervals
and leaf counts per call. The dt printed at the ninth clock schedules
the next interval and does not enter the comparison.

For each call and energy channel, let r denote the integrated duration
divided by the endpoint duration. The change at fixed mean power is
(r − 1) E_endpoint. Subtract the fixed-power term from the measured
difference E_integrated − E_endpoint to obtain the remainder. A nonzero
remainder can reflect nonlinear source integration, changed prior gas
states or limits on stored energy. The decomposition cannot isolate
a unique physical cause or establish timestep convergence.

Heating and cooling report the positive and negative magnitudes of
net cell updates. The stored gas energy change is signed. Summing
the absolute differences of the call totals before combining signs
reveals cancellation between visits. Cancellation within a visit
remains unresolved. The comparison excludes stars, AGN and metals.

### Composition controls using the integrated cooling duration

After validating the endpoint and integrated clocks, use the same
[reader](../../tools/lcdm_g434_l12_density_reader.sbatch) with either
`--clock-integrated-metal` or `--clock-integrated-primordial`, followed by
`FULL_REVISION 1746560 BUILD_JOB BINARY_SHA256 INTEGRATED_CONTROL_JOB`.
The last argument identifies the metal-free integrated run for both
comparisons. The legacy thermal run uses a different executable. The
new variants verify the control build, binary, effective namelist except
for the metal switch, initial density and recorded integrated clock.
The composition comparison requires matching duration diagnostics on
all 16 cooling calls. A change in time sampling invalidates attribution
to composition alone.

The metal run isolates the reader floor with the zoom tracer in slot
18. The primordial run adds explicit H and He fractions of 0.76 and
0.24 to slots 7 and 8. Both use the same initial-step schedule with
zero requested dumps. Neither run injects newly synthesized metals,
forms stars or activates black holes. Stellar enrichment and AGN
feedback still need separate evolution tests. No simulation result
is implied by availability of the two runner options.

### A lower bound on mesh growth at fixed particle resolution

The [z99 log](reader_1746923/run.log.gz) gives 7,093,624 level-12
octs initially and 8,442,119 at the next mesh report. Each contains
eight leaves. The increase from 56,748,992 to 67,536,952 cells equals
19.01 per cent of the initial volume at level 12. Even if every
initial fine cell remains covered, at least 10,787,960 final cells
lie outside the original level-12 region, or 15.97 per cent of the
final fine volume. The bound uses comoving volumes at a fixed level.

The [effective settings](reader_1746923/effective.nml) preserve
existing children during flagging. In solver cf884fa the fixed-map
branch in patch/lagRamses/flag_utils.kjhan.f90 lines 967–973 sets
the refinement flag for a parent with a child. The flag_fine routine
then calls smooth_fine after userflag_fine at lines 88–94. The array
nexpand defaults to one per level. The single namelist value of one
leaves the other entries at one. Buffering can therefore add cells
on successive passes. The global grid totals do not identify how
many cells each operation added. The RAR_AMR_MAP diagnostic in
rho_fine.kjhan.f90 lines 339–350 counts the active cells on rank one
only. The global mesh reports supply the volume bound.

The [reader comparison](../../tools/lcdm_g434_birth_reader.py)
also counts the minimum number of leaves without a particle centre
of matching or finer initial mass resolution. For each minimum level
subtract the initial number of particles at or above the level from
the final number of leaves at or above the level and truncate at zero.
The estimate assumes one particle per initial leaf and no splitting.
The level-12 bound again gives 10,787,960 cells. The two sets of cells
need not coincide. Particle displacements can move a fine centre outside
the original region. CIC can supply mass to cells without a centre.

For the zoom comparison, keep the particle mass selection independent
of the local AMR level. The present bound gives neither the fraction of
coarse particles inside the halo nor the resolution of a particular
rotation-curve bin. Both require spatial measurements. No frozen mesh
or new high-resolution particle population follows from the flag setting.

### Force from lower resolution CDM in the same cutout

For a future complete CDM hydro snapshot, pass `--ic-reader` with
the archived reader_1746923 directory to
[rar_zoom_source.py](../../tools/rar_zoom_source.py). The option
requires the full initial CDM mass census. The cutout includes
particle centres within the selected periodic cube. Deposit a second
CDM grid with all initial mass classes coarser than the finest class.
Allow an additional double precision cube (8 N³ bytes) during force
reconstruction and one extra periodic Poisson solve. No additional
simulation dump is needed. FDM has no such CDM decomposition.

Use the same fourth-order force, interpolation, and centre subtraction
for the coarse grid and the full halo. Subtract the signed coarse radial
acceleration at each azimuth before taking ring medians. Recompute
circular speeds and RAR residuals with the original baryonic field.
The coarse_cdm report records the midplane force samples, maximum
absolute force per ring and changes in km/s and dex (full minus retained).
A nonpositive median prevents the corresponding speed or logarithmic
comparison. The three primary fields and mirror-plane comparison retain
all sources.

The [synthetic check](../../../tests/test_rar_zoom_source.py) places
one coarse source 2 kpc from the centre outside rings at 0.5 and 1 kpc.
The centre-subtracted force points radially outward along the direction
to the source and inward at right angles. Counting coarse centres inside
a sphere alone misses this tide. A separate mixed-mass fixture compares
the subtraction with a direct solve retaining only the fine CDM and
baryons.

Removing coarse mass also removes physical gravity. The difference
measures sensitivity to the included particles. A converged estimate
of the discretization error requires matched higher resolution runs
and a cutout size check. Sources outside the cube and their earlier
influence on the disc cannot be reconstructed by subtraction.

### Gas contributions to a measured RAR bend

For a midplane triplet with consistent rotation sign and positive
density-weighted inward gravity, gas_budget separates the difference
between the streaming and gravitational log-acceleration bends.
The same subtraction applies to RAR residuals at fixed baryonic
acceleration because the empirical reference cancels ring by ring.

Use the definitions of G, U and S above. The squared-speed difference
G minus U equals the sum of azimuthal variance, thermal support,
radial and vertical transport, and the unclosed remainder G minus S.
For each term X use the following signed contribution per ring in dex.

    -X [ln(G) - ln(U)] / [(G - U) ln(10)]

At equality the expression becomes -X / [U ln(10)]. This prescription
integrates the logarithmic derivative along a straight path with all
terms added together. The sum is exact, including cancellation between
terms. The split is a convention, not a causal intervention. Apply
the original signed triplet weights to each contribution before
comparing with streaming_minus_gravity_dex. Missing spatial derivatives
leave the split unavailable. No sign is assigned to a missing term.

When all three azimuthal median forces are positive, add the separate
weighted_minus_median_dex to recover streaming_minus_median_dex.
The sampling change can cancel a physical support term. Neither
statistic models beam averaging or emission weighting. Inspect the
existing radial and vertical stencil diagnostics for shared leaves.
No additional snapshot is required.

### Six-ring streaming comparison at matched baryonic acceleration

With a gas view, rar_zoom_cutout_compare samples all midplane rings
and azimuths at the native force locations. The three view indices
still select only the projected octant check. Use a finite slab and
at least one extra radial sample on each side for momentum gradients.

rar_zoom_equal_gbar retains the force-selected pairs. Read balanced_gas
for the same six log-acceleration weights in each reconstruction.
QUMOND minus gas equals QUMOND minus reconstructed halo plus reconstructed
halo minus native median minus the streaming shift from the native median.
A sign reversal describes a signed contrast only. Gas comes from the
CDM snapshot and supplies neither a QUMOND hydro prediction nor an HI map.

Inspect native_support_certified and both momentum_budget stencil flags.
False indicates shared cells or central contamination. Null indicates
incomplete support information. A numerical decomposition may still
close on unresolved cells. Missing gradients leave the net streaming
shift available without a decomposition. Check convergence separately.
Only synthetic tests have exercised the new comparison.

### Projected rotation on the same six rings

Supply beam_cov_kpc2 in the gas view and optionally heights_kpc.
The three original indices still control the alternating octant check.
For each covered ring the first cosine coefficient instead estimates
rotation as the sum of eight LOS velocities times cos(phi), divided by
4 sin(i). Compare point sampling in the midplane, density-weighted
midplane beam centroids and density-weighted volume beam centroids.
All models share the simulated CDM gas density. Circular velocities
use the local radial force. The gas channel includes noncircular motion.

Read balanced_projection on the original baryon-selected pairs. The
balanced weights act on 2 log10(abs(V)) minus log10(R). The common
unit conversion cancels. Beam shifts subtract point gaps from thin
beam gaps. Thickness shifts subtract thin beam gaps from volume gaps.
Null entries retain pairs with incomplete five-sigma coverage, invalid
force samples or inconsistent rotation. Other model gaps remain usable.

Inspect first_harmonic.covered_indices for row order in
effective_leaves_by_covered_ring. Each entry counts effective AMR leaves
per aperture. Overlapping beams can reuse leaves. Check angular aliasing,
radial and height quadrature, slab extent and resolution before inference.
The density proxy lacks neutral fraction and emission modelling. The
analytic synthetic disc tests establish projection conventions only.

### Angular sampling of projected rotation

For more than eight azimuths, first_harmonic.all_angles repeats the
estimator on every sampled direction using 2/N instead of 1/4. All
directions share the original source quadrature. Only the number of
sky apertures changes. Read balanced_projection for each reconstruction.
all_minus_octants_dex gives the dense gap minus the eight-angle gap at
fixed radii for point, beam and optional slab. angular_sign_reversal
is null for missing or numerically zero gaps (absolute value at most
1e-13 dex). A dense aperture touching an outward force can invalidate
only the affected model and channel. Inspect coverage before comparisons.

On eight angles cos(7 phi) equals cos(phi). A synthetic 70 km/s rotation
plus an 11 km/s seventh cosine term gives 81 km/s on eight directions
and 70 km/s on 24 and 64 directions in the narrow-beam test. A second
test sets a 15 km/s model bump against a 10 km/s gas bump with a 10 km/s
seventh harmonic. The point-sampled model minus gas bend reverses sign
between eight and 64 directions. Both tests use prescribed fields.
Neither establishes contamination in a particular galaxy. Convergence
of the source quadrature requires a separate change in azimuth count.
