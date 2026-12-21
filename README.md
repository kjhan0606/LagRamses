[1]: https://ramses-organisation.readthedocs.io/en/latest
[5]: https://bitbucket.org/vperret/dice
[6]: https://bitbucket.org/ohahn/music
[7]: https://github.com/osyris-project/osyris
[8]: https://github.com/pynbody/pynbody
[9]: https://yt-project.org

# cuRAMSES

**cuRAMSES** is an in-house, performance-optimised fork of the
[RAMSES](https://bitbucket.org/rteyssie/ramses) cosmological AMR code,
developed at the Korea Institute for Advanced Study (KIAS) for the
Horizon Run 5 and HR6 simulations. The cuRAMSES contributions
(recursive *k*-section domain decomposition, Morton-key hash-table
neighbour lookup, FFTW3 direct Poisson solver, spatial hash-binning
for SN/AGN feedback, variable-rank HDF5 restart, and CUDA-accelerated
multigrid/Godunov kernels) are bundled under [`patch/cuRamses/`](./patch/cuRamses/).

### Upstream lineage

cuRAMSES is derived from
[`bitbucket.org/rteyssie/ramses`](https://bitbucket.org/rteyssie/ramses)
master branch at commit
[`d92cd7d9`](https://bitbucket.org/rteyssie/ramses/commits/d92cd7d9)
(2016-11-08, RAMSES version 3.10), as identified by `git`-blob-hash
intersection of all unmodified base-directory source files. The
sub-grid physics (sink particles, AGN feedback, supernova feedback,
metal yields) trace back to the Horizon-AGN version of RAMSES
maintained by Yohan Dubois and collaborators, which is itself
not publicly distributed.

### Companion paper

J. Kim, *cuRAMSES: Scalable AMR Optimizations for Large-Scale
Cosmological Simulations*, MNRAS (2026, in revision).
Cite this paper when using cuRAMSES.

### Acknowledgements

The cuRAMSES contributions in [`patch/cuRamses/`](./patch/cuRamses/)
rest on contributions from many people:

- **Romain Teyssier** — public release and continued development of RAMSES.
- **Yohan Dubois** — Horizon-AGN version of RAMSES, on which the present
  in-house lineage is based. We thank him for sharing his code.
- **Taysun Kimm** — chemical enrichment model (alpha-element and stellar-wind yields).
- **Christophe Pichon, Sébastien Peirani, and Julien Devriendt** — design
  discussions on the Horizon-AGN code and simulation.
- The upstream RAMSES developer community for continued maintenance and
  improvements (see [`CONTRIBUTORS.md`](./CONTRIBUTORS.md) for the
  full list).

cuRAMSES is supported by the Korea Institute for Advanced Study and the
KIAS Center for Advanced Computation. J.~Kim is supported by KIAS
Individual Grants (KG039603).

### Build

### Equilibrium table cooling (`exact`)

In `PHYSICS_PARAMS`, set `cooling=.true.`, `cooling_method='exact'`, and
`grackle_table` to an absolute path to the existing Grackle binary table.
This uses precomputed equilibrium net cooling/heating and molecular weights,
not runtime Grackle or a non-equilibrium species integrator. Build without
`-Dgrackle`; `gamma=5/3` and `neq_chem=.false.` are required. `compare` retains
the original RAMSES cooling update and compares it against this solver.

The exact solver bilinearly interpolates the density/metallicity corner rates
and molecular weights first, constructs an energy/rate curve, and analytically
integrates its piecewise-linear segments. Equilibrium roots use the same
curve and cannot be crossed. “Exact” applies to that discretized curve at
fixed density, metallicity and radiation background, not the underlying
continuous cooling physics. Inputs outside the tabulated domain still clamp
to the table boundary, including zero metallicity if no primordial plane is
present; the table coverage and UV/dust assumptions must be checked before
production. Individual metal abundance ratios are not cooling-table axes.

Run the bounded analytic regression with
`bash simulation/snrt/tools/test_eunha_exact.sh` using GNU Fortran.

### Build options

### Short physics switches for generated namelists

`mkrun.py` and `patch/cuRamses/aux/ramses_nml_generator.py` accept short
command-line switches that expand to existing namelist fields. These are
**input-generation options**, not `make` options: they do not compile an
executable or submit a job. Run the following from the repository root:

```bash
python3 mkrun.py --dmo
python3 mkrun.py --hydro --no-dust --no-ray --no-uvb --no-agn --nspecies basic
python3 mkrun.py --mode gui --hydro --no-dust --no-ray --no-agn --nspecies basic
python3 patch/cuRamses/aux/ramses_nml_generator.py --import hydro_base.nml --hydro --no-dust --no-ray --no-uvb --no-agn -o lean.nml
python3 patch/cuRamses/aux/ramses_nml_generator.py --import old.nml --nspecies basic --grackle-data-file rates.h5 -o basic.nml
```

| Generator option | Result | Build requirement / limitation |
| --- | --- | --- |
| `--dmo` | Cosmological N-body + gravity; gas physics off | No chemistry or dust library is needed; keep FFTW for base-grid gravity. |
| `--hydro` | Cosmological gas + N-body + gravity | Select the cooling/feedback model separately. |
| `--no-dust` | Dust evolution and dust submodels off | A dedicated dust-free binary may use `DUST_LIVE=0`. |
| `--no-ray` | `radiation_transport='none'` | Does not imply `SNRT=0` or `USE_CUDA=0`; matter modules can still need SNRT infrastructure. |
| `--no-uvb` | Uniform UV background off | Use rate data consistent with that background choice. |
| `--no-agn` | Sinks, sink creation, accretion and AGN feedback off | Also disables non-AGN uses of the shared sink module. |
| `--nspecies=basic` | Existing nine-species Grackle NEQ network | Requires `GRACKLE_NEQ=1 HDF5=1`; currently forces local RT/dust off. |
| `--grackle-data-file PATH` | Select the Grackle HDF5 rate/UV data | Requires `--nspecies=basic`; not the `exact` solver's binary table. |

Use the spelling `nspecies`. Both `--nspecies=basic` and
`--nspecies basic` are accepted. No arbitrary species count is implemented.

`--dmo` selects cosmological collisionless matter and disables gas physics,
sinks, local radiation transport, dust, AGN, CR and MHD. Do not
combine it with `--nspecies basic`. `--no-dust` disables dust mass evolution,
dust submodels and IR dust feedback. `--no-ray` disables only local radiation
transport; the metagalactic UV background remains controlled by
`haardt_madau`. Use `--no-uvb` to disable that background independently.
`--no-agn` disables the sink module and creation, the legacy AGN switch,
accretion, jets and IR feedback from accreting sinks. This also turns off
non-AGN uses of the shared sink module.
`--nspecies basic` means the existing nine-species Grackle non-equilibrium
network, not a new species-count namelist field. It selects that route's
supported no-local-RT/no-dust configuration while leaving the uniform UV
background independent. It requires a matching `GRACKLE_NEQ=1 HDF5=1`
executable and Grackle HDF5 rate/UV data. Supply the table with
`--grackle-data-file PATH` (which requires `--nspecies basic`), keep it in the
imported namelist, or set `GRACKLE_NEQ_DATA_FILE`; otherwise `mkrun.py` asks
for the table path. Match the table's UV content to the `--no-uvb` choice.
The quick switches override conflicting values
from the advanced editor and are recorded in the generated namelist comment.
`mkrun.py` continues to ask for cosmology, resolution, IC and output choices.

### Adaptive MPI domain decomposition

Use `python3 mkrun.py --adaptive-balance hilbert` or
`python3 mkrun.py --adaptive-balance ksection` with a DMO or hydro setup.
The same switch works with `--mode text`. It preserves your physics options.
For an existing namelist, the equivalent entries in `&RUN_PARAMS` are

```fortran
ordering='hilbert'  ! or 'ksection'
memory_balance=.false., cost_weighting=.true., nremap=0
time_balance_alpha=0.3, lb_timing_interval=1, lb_timing_ema_alpha=0.25
remap_thresh=0.05
```

Each coarse step measures elapsed work by MPI rank and AMR level, including
radiation, chemistry and hydro. The sample excludes child-level time, the
output block and the blocking application MPI calls wrapped by the build.
It estimates a common cost per unit of work for the rank's region at that
level. It does not time individual cells. Grid history follows ownership
changes and compaction. A restart begins with neutral spatial weights.

The newest observation contributes 25% to the moving average. The spatial
ratio is limited to 0.5–2 before blending 30% into the work model.
The integer weights carry rounding residuals between leaves of the same
AMR grid. Automatic remapping checks the imbalance, the minimum interval
(8 coarse steps by default), estimated savings and grid capacity.
Sampling every step does not require moving grids every step.
Compare total elapsed time including migration
on the intended workload. To use analytic work weights alone, set
`time_balance_alpha=0`. The default memory-based mode remains available
with `memory_balance=.true.`.

### Conservative gas entropy limiter

For periodic 3-D gas runs, `hydro_entropy_limit=.true.` in
`&HYDRO_PARAMS` enables the conservative Euler entropy limiter. Both namelist
generators accept `--hydro-entropy-limit` and select CPU hydro and conserved
AMR interpolation (`gpu_hydro=.false.`, `interpol_var=0`). The option
defaults to off. It requires `SOLVER=hydro`, `NENER=0`, `scheme='muscl'`,
`beta_fix=0` and `eeos_poly_coeff=0`, with isothermal gas, SGS and relative
dust dynamics off. Other GPU solvers remain selectable.

The limiter checks thermal energy and a local entropy bound after the face
update. It applies a shared MUSCL/LLF flux blend to mass, momentum, total
energy and advected fields, including fine-to-coarse reflux. AMR
prolongation applies the same entropy bound from the parent and six donors.
It contracts all child deviations by one factor when needed, preserving
the parent volume averages. Gravity, cooling, feedback and radiation-matter
exchange still act after the Euler check. If the flux trials cannot admit
the state, the run stops with the coarse step and level in the error message.
The entropy comparison includes a 128-machine-epsilon relative energy
allowance for coarse/fine flux summation; positive thermal energy is required.

A seven-cell stencil from the step-89 CAMB checkpoint reproduced an
entropy loss despite positive thermal energy. The Intel regression gave a
minimum child entropy indicator of 1.95e-5 times the stencil minimum
before limiting and matched that minimum within 2e-12 relative afterward.
The checkpoint already contains low-entropy gas from the earlier
unlimited evolution. First-light qualification therefore needs a replay
from the original thermal initial conditions.
The two-level M5/dust/CHIMES restart reached coarse step 5 and closed
six stellar emission, absorption and dust-heating intervals. Its maximum
photon residual relative to injection was 2.23e-14.

The Intel MPI CPU build passed a three-step 128-cubed M5/dust/CHIMES
restart across the sub-kelvin receiver failure (Grammar job 1744546).
The same executable restored a two-level AMR checkpoint, evolved its 37
stars and completed six coupled emission/absorption intervals (job 1744560).
The extended 128-cubed run isolated a separate step-89 failure. The
gravity-predicted low-order flux left positive thermal energy but fell below
the local entropy bound. The limiter now uses the unpredicted Euler state
for the low-order LLF faces. The MUSCL predictor and the gravity source
update are unchanged. The corrected Intel MPI binary restored the step-89
checkpoint and completed the M5, dust and CHIMES updates through step 92.

These checks cover the tested cold-gas intervals and a source-active AMR
reference. The first-light cosmological continuation and the production
radiative AGN SED domain need separate evidence.

Live M5 angular reconstruction normally uses FP64. If the normalized
entropy solve stalls, the CPU retries the same discrete closure in
extended precision using a decreasing quadratic dual regularization, with
the unregularized cold solve as a fallback. The returned nonnegative FP64
angular measure must meet the original 2e-12 normalized moment tolerance.
The exceptional measure
uses the existing stage-local replay storage. In automatic CUDA/OpenMP
mode, a numerical CUDA closure failure retries the unpublished batch on
the CPU. Forced CUDA reports a numerical closure failure explicitly;
device and lease errors are still rejected.

### Matching compile-time options

Build in a separate clean build tree for each field/physics profile. Changing
`GRACKLE_NEQ`, `DUST_LIVE`, `NENER`, `SOLVER`, or CUDA options requires rebuilding
the affected objects; an existing executable is not updated by generating a
namelist. Restart files must match the compiled field layout and metadata.
Preserve the `bin/Makefile` source precedence (`patch/lagRamses` before
`patch/cuRamses` and the base directories); do not reorder `VPATH` to resolve
a build error.

The following are build profiles for a configured build tree, not commands
to run together in a shared directory. Library/compiler paths must match the
host. `make -C bin` uses the repository's current `bin/Makefile`:

```bash
# DMO, or hydro with the original/equilibrium-exact cooling route
make -C bin HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 \
  GRACKLE_NEQ=0 DUST_LIVE=0 CHIMES=0 CHIMES_CUDA=0 SOLVER=hydro NENER=0

# --nspecies=basic: nine-species non-equilibrium chemistry
make -C bin HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 \
  GRACKLE_NEQ=1 GRACKLE_DIR="$HOME/local" DUST_LIVE=0 CHIMES=0 \
  CHIMES_CUDA=0 RADIOACTIVE=0 SOLVER=hydro NENER=0

# SNRT infrastructure + live dust + CPU CHIMES
# Replace these installation paths with compatible, double-precision builds.
make -C bin HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=1 \
  GRACKLE_NEQ=0 DUST_LIVE=1 CHIMES=1 CHIMES_CUDA=0 \
  CHIMES_DIR=/path/to/built/chimes SUNDIALS_DIR=/path/to/sundials \
  SOLVER=hydro NENER=0
```

`USE_CUDA=1` compiles GPU support independently of whether local RT runs.
For Grackle NEQ, GPU Poisson can be enabled, but `gpu_hydro=.false.` remains
required for the supported composition-conserving hydro path. The generators
write this choice explicitly. CPU OpenMP support comes from the configured
compiler flags (currently `mpiifx -qopenmp`); set `OMP_NUM_THREADS` and allocate
matching CPUs at execution time.

`SNRT=1` builds shared radiation/matter infrastructure; it does **not** require
`radiation_transport` to be enabled at runtime. In this Makefile both
`DUST_LIVE=1` and `CHIMES=1` require `SNRT=1`, even for a no-ray matter run.
For CHIMES GPU hybrid support, additionally set `USE_CUDA=1 CHIMES_CUDA=1`
and provide `CHIMES_CUDA_SUNDIALS_SOURCE_DIR`,
`CHIMES_CUDA_SUNDIALS_BUILD_DIR`, and `CHIMES_CUDA_SUNDIALS_INSTALL_DIR`.
Select `SNRT_CHIMES_COMPUTE_BACKEND=cpu|hybrid` at execution time; CPU is the
default. See the backend limitations below. `GRACKLE_NEQ=1` cannot be combined
with `CHIMES=1`, `DUST_LIVE=1`, or `RADIOACTIVE=1` in this build.

### Nine-species non-equilibrium Grackle

Build a separate hydro executable with `GRACKLE_NEQ=1 HDF5=1 DUST_LIVE=0
CHIMES=0` and no legacy `-Dgrackle`. `GRACKLE_DIR` points to a matching
double-precision installation (default `$HOME/local`). The default field
profile gains nine passive densities, normally NVAR=27 with NENER=0.

Select `cooling_method='grackle_neq'`, `cooling=.true.`, `metal=.true.`,
`gamma=5/3`, `neq_chem=.false.`, `radiation_transport='none'`, and
`dust_mass_enabled=.false.`. Set `grackle_neq_data_file` to the **HDF5**
Grackle rate/UV file, not the equilibrium exact solver's binary table.
`haardt_madau` enables the uniform UV background; use a matching noUVB table
when disabled. In cosmological runs, the UV background follows RAMSES'
instantaneous `z_reion` switch (off for `z >= z_reion`, on below it), with the
same starting-redshift cap used by the legacy cooling initialization.
`self_shielding` selects Grackle's method 3 and requires a
compatible shielded metal table. `grackle_neq_h2_shielding=0|2|3` selects no
H2 shielding, a cell-width column approximation, or the local Jeans length.
The cell-width option is not a resolved line-of-sight RT calculation.

Species order: HI, HII, H-, HeI, HeII, HeIII, H2, H2+, electron. Fields are
Grackle hydrogen-mass-equivalent densities for electrons and physical
species mass densities for nuclei/molecules. Initial HII and H2 nucleus
fractions are `grackle_neq_initial_hii=2e-4` and
`grackle_neq_initial_h2=2e-6`. Existing element fields supply H/He inventories;
otherwise fresh ICs initialize the primordial H/He mixture after subtracting
the total metal mass. Restarts require matching HDF5 species-field metadata
and NVAR; missing chemistry is not silently reconstructed from an old dump.

H/He/H2 chemistry and internal energy evolve together; the equilibrium exact
and CHIMES sinks are not additionally applied. Metals remain equilibrium
and total-metallicity based. The hydro EOS remains fixed gamma=5/3, an
effective-model approximation for molecular gas, not a variable-gamma
molecular EOS. Stellar-return composition changes add neutral H/He; removal
preserves existing ion/molecule fractions. Delayed-cooling cells evolve
chemistry at fixed thermal energy. No dust formation, grain cooling,
photoelectric heating, or local RT rates are enabled in this route.

Private Grackle contexts isolate OpenMP owners. Cells with identical H/He
ratios and cooling masks are batched without rounding the abundance ratio.
Hydrogen, helium, charge and positivity checks precede commit; failed tiles
do not overwrite their input state. MPI, multi-level AMR and restart
qualification must be judged from integrated tests, not the bridge alone.

AMR caution (2026-10-08): fixed-level Grackle qualification does not cover
cold-gas prolongation. The 128³ adaptive baseline reproduced negative
internal energy on level 8 even with cooling disabled. A scoped conservative
prolongation limiter for `grackle_neq`, `interpol_var=0`, hydro/NENER=0
passed the original-IC two-step MPI4/OMP2 check (job 415996), including
level-8 hydro/cooling. This is not late-time production qualification.
The limiter contracts child deviations while preserving parent averages;
its roundoff reserve is measured in energy ULPs, not a temperature floor.
`mkrun.py` selects this conservative path for Grackle; other existing
model defaults are unchanged. `interpol_var` belongs to
`REFINE_PARAMS`, not `HYDRO_PARAMS`. Internal-energy interpolation
(`interpol_var=1`) is a diagnostic alternative, not proof of total-energy
conservation. See the [active AMR repair and calibration record](./provenance/galaxy128_grackle_calibration_baseline_2026-10-08.md).
The [native prolongation regression](./simulation/snrt/tests/test_grackle_conservative_prolongation.f90)
retains the four thermal cases executed in job 415996. Link it against the
matching hydro/NENER=0 build objects (excluding the RAMSES main object)
and that build's libraries; it calls the actual `interpol_hydro` routine.
Its optional `--reproduce-mass-closure` mode, linked to the retained uncorrected
build, uses a closed, variable-composition
stencil to reproduce the independent-minmod mass defect while verifying the
conservation of each parent field. An expected-defect result is not a repair
or production pass, nor an attribution of the observed cosmological failure.
The corrected Grackle path uses the final child density with parent metal,
11-element and nine-species fractions, preserving each carrier's parent mean.
`--verify-mass-closure` checks this on the same stencil and verifies that an
inconsistent parent is preserved rather than silently normalized. Subcell
composition slopes are first order; density/momentum/energy reconstruction
and unrelated passive fields keep their existing numerical treatment.
Grackle's CPU MUSCL path also closes the temporary face composition before
the Riemann solve, restricted to the face states actually consumed by that
solve. `--verify-face-closure` checks both flow directions and zero-mass-flux
LLF interfaces along each of x, y and z, positive periodic updates, independent
element inventories, nuclear species budgets and electron charge. GPU hydro does not
yet implement this correction and is rejected for `grackle_neq`; GPU Poisson
remains supported. Both namelist generators enforce the same distinction and
write the CPU hydro choice explicitly: CUDA builds otherwise default to GPU
hydro, even though the setup database's default is False.

A reference build is provided as [`bin/Makefile`](./bin/Makefile) /
[`patch/cuRamses/Makefile`](./patch/cuRamses/Makefile). The default
configuration uses the Intel `ifx` compiler with HDF5 parallel I/O and
optional CUDA acceleration (`make HDF5=1 USE_CUDA=1`). 128-bit Morton
keys for deep-AMR runs are enabled with `MORTON128=1`.

CHIMES users choose the cell solver before launching RAMSES:

```bash
export SNRT_CHIMES_COMPUTE_BACKEND=cpu     # default; CPU CVODE
# or
export SNRT_CHIMES_COMPUTE_BACKEND=hybrid  # CPU CVODE/LU + asynchronous GPU dark RHS/cooling
```

With no backend variables set, CPU is the default. `hybrid` selects the
level-queue CPU/GPU scheduler automatically and requires `CHIMES_CUDA=1`
and a GPU allocation. It does not implement a device-resident CVODE controller.
The device chemistry RHS supports dark chemistry. A nonzero `N_spectra` is
eligible only when every retained photon-group density is no greater than
`DBL_MIN * (1 + 256*epsilon)`. CHIMES maps zero input to `DBL_MIN` before
integrating logarithmic photon variables, and the `exp(log(DBL_MIN))` round
trip can be slightly above the floor. This keeps the
full CVODE state dimension for hot/atomic transition solves while allowing
their dark RHS and cooling work on the GPU. Resolved photon fields remain on
the CPU; the separate M5 spectral photo operator also remains a CPU path. The
earlier blanket `N_spectra != 0` rejection forced zero-photon transition
solves with retained spectrum slots onto the CPU. The first retest (job
`440761`) still fell back because it exposed the log-floor roundoff; the
follow-up narrow sentinel rule is pending rebuild and integrated verification.
The earlier M5+dust+CHIMES restart result from job `440742` was numerically restart
consistent, but its resumed leg recorded zero CHIMES GPU calls. The follow-up
sentinel rule and stricter per-rank runner check are awaiting a repeat run, so that
earlier result does not qualify hybrid restart execution. The cooperative
level queue is used by M5's `material_tile` in hybrid mode and by the
radiation-off dark-material runtime. The CPU-only M5 path retains its OpenMP
dynamic cell loop. M5's spectral photo operator remains on the CPU; the hybrid
device path accelerates only eligible dark chemistry RHS and cooling work.
On the paired manual `lageunha` Ada smoke (same binary/inputs, MPI2/OMP4),
CHIMES CPU vs hybrid elapsed times differed by less than 1% in both continuous
and resumed legs; this shows no end-to-end speedup and does not qualify
production scaling.
Do not combine this selector with contradictory legacy
`SNRT_CHIMES_CVODE_BACKEND`, `SNRT_CHIMES_RHS_BACKEND`, or scheduler settings.
Legacy lower-level selectors remain available for explicit experiments.
The qualified 512-cell dark-network fixture measured approximately 1.05x
speedup for the default mixture, but 0.79x for the mixed composition: hybrid
is opt-in, not a universally faster default. These figures do not measure the
photo-coupled M5 production path.

The independent dust/CHIMES path can also use the experimental
`SNRT_CHIMES_COMPUTE_BACKEND=cuda_integrated` in a matching CHIMES/CUDA build
even with `radiation_transport='none'` and all other GPU modules disabled.
CHIMES then requests the shared stream pool at serial startup. This backend
is experimental, not a demonstrated production speedup; CPU remains the
default. See the [native runtime guide](./simulation/snrt/NATIVE_RUNTIME.md)
for requirements and current numerical/performance limits.

Set `SNRT_CHIMES_PRIMORDIAL_IGM=1` to enable the reference thermal
extension for 1--10 K diffuse primordial gas in cosmological CHIMES
transition calculations. It requires the UV background and relative dust
motion to be disabled. Use a physical initial electron abundance for CMB
Compton exchange. The extension evolves hydrogen case-B recombination and
uses the existing photon absorption transaction, including D03 opacity for
trace dust. Its admission bounds are nH <= 0.03 cm^-3, total heavy-element
nuclei per H <= 1e-8, H II per H <= 0.02, ionized He per H <= 1e-8,
molecules per H <= 1e-4, and dust mass and surface area no greater than
1e-8 of their Milky Way normalizations. Below 10 K with illumination, it
requires the total molecular column to be at most 1e12 cm^-2, so that
optically thin molecular rates apply. Either direction of a 10 K crossing
hands off only the remaining dark interval, without repeating photoabsorption.
Apply [the lower-root patch](simulation/snrt/data/chimes_low_temperature_root.patch)
after `chimes_native_receiver.patch` and rebuild the CHIMES library before
enabling this extension. The bidirectional model has a distinct CHIMES
restart identity and must be enabled consistently across restarts.

The 128-cubed CAMB continuation from the step-89 checkpoint reached coarse
step 138 (a=0.03989) before CHIMES rejected a receiver at 0.997676 K.
The low-order hydro correction no longer triggered the stop. The CHIMES
1 K lower admission limit remains in force. The continuation has not
qualified cosmological stellar first light or dust heating. The step-89
checkpoint remains the latest verified restart point for this run.

For a receiver rejected below 1 K, the runtime now also records one
`SNRT_CHIMES_SUBK_STATE` row for the failure. After the MPI rank and cell
index it reports the scale factor, solid charge per H nucleus, absolute
maxima of the incident photon number and energy, absolute maxima of the
emitted photon number and energy, the nine receiver controls, the 11 gas
element abundances, and the 157 species abundances. The abundances are
normalized to the number of hydrogen nuclei. The record is sufficient to
check the primordial composition limits and reconstruct a dark receiver
when all four photon maxima are zero. The earlier status-2 record did not
include the electron fraction or the radiation field.
Option `SNRT_CHIMES_PRIMORDIAL_IGM=2` adds experimental local He II
recombination and reionization of H by helium recombination photons. It
uses the physical local-absorption limit in cells with hydrogen optical
depth at the He I edge at least 100 across one cell, He II per H at most
`1e-5`, and He III per H at most `1e-8`. It uses the He I rate fit at
3.162--10 K and has a separate restart identity. The tighter original
limits apply outside these conditions.

Option `SNRT_CHIMES_PRIMORDIAL_IGM=4` is an experimental extension of mode
1 for dark gas in 0.5--1 K. It retains the mode-1 low-density and
primordial-composition limits, requires zero incident and emitted photons
and zero dust. For a cell treated as a homogeneous cube, the fraction
of isotropically emitted ground-state recombination photons that can leave
the cell is at most `min(1, 3/(2*tau_HI))`, with the optical depth evaluated
at 13.6 eV. The 0.5--1 K threshold formulas give ground-to-excited rate and
kinetic-cooling ratios below 0.17 at 1 K, decreasing towards lower
temperature. Taking a conservative upper ratio of 0.5 and a declared 1%
error budget for either missing ground-state coefficient gives
`tau_HI >= 75`. This is a local cell-leakage bound under homogeneous-cell
assumptions. Photons leaving one cell can be absorbed by its neighbors.
The hydrogen case-B rate and kinetic cooling use the
low-temperature shapes of [Seaton (1959), equations 36 and 52](https://doi.org/10.1093/mnras/119.2.81),
with the ground-state contribution removed and both coefficients matched
to the Hui--Gnedin values at 1 K. Compton exchange uses the actual gas
temperature. Mode 4 writes a distinct checkpoint identity. Selecting it
can resume a mode-1 checkpoint when the tables, field layout, constants,
and dark-fast setting match exactly. The reader logs this forward
transition. A mode-4 checkpoint cannot be used to resume with mode 1.
The default and modes 1 and 2 retain their original temperature coverage.

Set `SNRT_CHIMES_DARK_FAST=1` to try a CVODE relative tolerance of
`1e-8` for source-free CPU chemistry in the primordial modes.
It requires zero incident photons and energy, zero additional CR ionization
and solid charge, and trace heavy nuclei, dust mass and grain surface.
Illuminated cells retain the standard tolerance. Failed solves and thermal
boundary events replay at the standard tolerance. The fast option changes
the checkpoint chemistry identity and remains experimental.

New cosmological HDF5 checkpoints store the proper-time endpoint used by
stellar source intervals. Earlier files reconstruct it from the FRW table.

New HDF5 checkpoints for M_N store the active spherical-harmonic
coefficients in FP64 without the unused angular padding. The format
retains the primary spectral encoding, all live IR bands, and the
per-cell H/He state. The reader accepts both the new format and supported
older padded files. Resuming a new M_N checkpoint requires a reader that
supports the compact format.

M_N transport normally replays the compact dual coefficients within a stage.
If the rounded coefficients cannot reproduce a converged angular solution at
the original normalized moment tolerance, retain its nonnegative angular
samples in temporary per-stage storage on CPU or CUDA. These samples are
released after transport; the FP64 checkpoint still stores only moments.

For experimental CHIMES worker assignment comparisons,
`SNRT_CHIMES_GPU_WORKER=thread0` permits only OpenMP worker 0 to submit
reaction batches to CUDA; other workers compute chemistry on the CPU.
The default `any` allows whichever worker acquires an available stream.
Both use the existing dynamic cohort scheduling. The selected GPU worker
still waits for each current-state RHS batch before continuing host CVODE;
fixed worker assignment alone does not guarantee acceleration.

`SNRT_CHIMES_CELL_SCHEDULER=level_queue` selects an experimental level-wide
queue for the RT-off cold CHIMES/dust path. CPU-only uses all OpenMP workers
on native cell solves. `cuda_integrated` makes every worker a broker unless
`SNRT_CHIMES_GPU_BROKERS` sets a smaller count. Each broker keeps up to 128
CVODE continuations and its own stream. A broker launches once enough of its
own fibers are blocked, so the rest of its host integration overlaps that
batch. One shared launcher was slower on H200: batches grew to about 64
cells, but a single stream cut the 512-cell hybrid to about 0.34× the
8-thread CPU wall. A level with fewer than 16 cells per worker stays on the
CPU, because a short GPU batch loses to the parallel CPU team. Chemistry
completes before the existing dust stage and collective level commit. Each
continuation resumes only after its own current candidate's GPU result is
ready; stale RHS values are not substituted. The matched one-broker 128³
test passed numerical regression but did not accelerate CPU-only. That
one-broker schedule is no longer the default.

The dark GPU RHS normally returns a compact FP64 result: species creation
and destruction rates plus the reaction fields read by host cooling. Full
reaction scratch remains on device. `SNRT_CHIMES_GPU_RESULT=full` retains
the previous full-result transfer for comparison; paired rate verification
and flux callbacks automatically use full results. Compact results do not
change the chemical network, CVODE tolerances, or thermal formulas.

### Optional SIDM and fixed galaxy density sources

Enable SIDM with `pic=.true.` and `sidm=.true.` in `&RUN_PARAMS`. The
default model uses a constant cross section and isotropic scattering.
The following example selects a Born Yukawa cross section with a local
effective transfer cross section per oct.

```fortran
&SIDM_PARAMS
  sidm_type='yukawa_born'
  sidm_v0=100.0
  sidm_cross_section=1.0
  sidm_angular='isotropic'
  sidm_macro_eff=.true.
  sidm_macro_nmin=32
/
```

`sidm_v0` is in km/s and `sidm_cross_section` is in cm^2/g. With fewer
than `sidm_macro_nmin` eligible particles or zero velocity dispersion, the
effective model uses the pair transfer cross section. It requires elastic
isotropic scattering. To sample the Born angular law for individual pairs,
set `sidm_macro_eff=.false.` (the default) and `sidm_angular='yukawa'`.
The older `sidm_type='yukawa'` has a different velocity dependence.

For controlled 3D Poisson tests, set `gravity_type` and `gravity_params`
in `&POISSON_PARAMS`. Coordinates and parameters use code units. The fixed
sources are centred on the box.

- `-2` uses stellar and gas discs. Entries 1-6 give the mass, radial scale
  and vertical scale of each disc, stars first.
- `-3` adds a truncated NFW halo. Entries 7-9 give the mass inside the
  truncation radius, the scale radius and the truncation radius.
  For both analytic modes, entry 10 optionally tapers the discs from
  80 percent of that radius to zero at that radius.
- `-5` reads `star_profile_code.dat` and `hi_profile_code.dat` from the
  run directory. Supply each profile locally as a row count (2-4096),
  then rows of strictly increasing nonnegative radius and nonnegative
  surface density. Entries 1-4 give stellar and gas exponential scale
  heights and the start and end radii of the linear gas taper.

### DMO startup and binary particle restart

When hydro, star formation, and sinks are all disabled, the run skips stellar
enrichment initialization and does not need a `STELLAR_ENRICHMENT_PARAMS` group.
A DMO build can also use `PHASE0_STELLAR_ENRICHMENT=0`. Plain `make` builds the
`ramses` target.

For hydrodynamic runs with star formation, the comparison-only legacy prompt
SNIa path is available in both builds. Enable it with `feedback_mode='legacy'`
and `allow_legacy_prompt_snia=.true.` in `STELLAR_ENRICHMENT_PARAMS`.
The SNIa heating term uses the SNIa column in the legacy yield table and
defaults to off. With `metal=.false.`, legacy stellar feedback looks up yields
at the fixed background metallicity `Z=0.02*z_ave`. Values outside the
table range use its nearest metallicity endpoint.
Hydro with `PHASE0_STELLAR_ENRICHMENT=0` can omit this group.
Channel-resolved SNIa with a delay-time distribution requires
`PHASE0_STELLAR_ENRICHMENT=1`.

The binary particle reader supports both legacy RAMSES part files without a
compact `ptypep` record and LagRamses files that store `ptypep` immediately
after `levelp`. It uses `part_file_descriptor.txt` when available; for older
descriptor-free files it checks the complete expected record layout before
reading and stops if the layout is ambiguous. Keep any descriptor alongside
its particle output files. A legacy file without `ptypep` can reconstruct only
the standard DM/star/sink classes from IDs and birth times; SIDM/ADM restarts
require the explicit particle-type record and are rejected otherwise. This
compatibility rule applies to binary particle restarts, not the HDF5 reader.

Refined-level multigrid phase profiling can be enabled independently with
`make MG_PROFILE=1 HDF5=1 USE_FFTW=1`. This retains the production `-O3`
flags and adds cumulative `MGPROF` reports; it does not enable the broader
debug instrumentation.

The CPU refined-level multigrid solver caches the centre and six face-neighbour
grid indices for the duration of each solve. Coarse MG levels also cache the
owner rank. The caches are rebuilt after the MG topology is constructed and
released during MG cleanup; their storage cost is 28 bytes per active fine grid
and 56 bytes per coarse MG grid when default four-byte integers are used. This
removes repeated Morton/hash lookups without changing the stencil or MPI
exchange backend. The fine-grid cache is shared with the optional CUDA upload
path.

Refined-MG halo exchanges honor the global `exchange_method` policy. With
`exchange_method='auto'`, the solver measures each level's fixed communication
graph once after constructing the MG hierarchy, caches separate forward and
reverse choices, and reuses them throughout the V-cycle. Sparse graphs use
nonblocking P2P. MG also keeps P2P for aggregate rank payloads up to 1 MiB,
because its existing rank buffers avoid the extra collective packing cost.
Larger intermediate graphs use the sectioned k-section schedule, while dense
bounded messages may use `MPI_Alltoallv`. The explicit values `p2p`, `ksection`,
and `alltoallv` force the corresponding backend. Backend selection is not
repeated inside the MG iteration.

### Sink and AGN JSONL diagnostics

The active [`patch/lagRamses/`](./patch/lagRamses/) sink implementation writes
two single-writer JSONL products. Both are enabled by default and can be
configured in `&physics_params`:

```fortran
smbh_capture_ledger = .true.
smbh_capture_ledger_file = 'smbh_capture_ledger_v1.jsonl'
agn_coarse_dump = .true.
agn_coarse_dump_file = 'agn_coarse_state_v1.jsonl'
```

The [SMBH capture ledger](./patch/lagRamses/SMBH_CAPTURE_LEDGER.md) records
each sink group immediately before irreversible merge compaction. Its JSONL
transaction contains the original global `sink_id`, surviving
`primary_sink_id`, primary flag, member state, and all unordered pair
diagnostics. A capture row is a numerical merge event, not by itself a claim
of physical binary formation or coalescence. Validate complete transactions
and restart duplicates with:

```bash
python3 patch/lagRamses/aux/validate_smbh_capture_ledger.py \
  smbh_capture_ledger_v1.jsonl
```

The [AGN coarse-step ledger](./patch/lagRamses/AGN_COARSE_STATE.md) writes one
row per `(nstep_coarse, sink_id)` before feedback deposition and accumulator
reset. It includes sink mass, gas and BH angular momenta, their alignment
angle, Bondi/Eddington/accreted rates and masses, radiative efficiency,
bolometric luminosity, feedback state, saved energy, and derived coherent-disk
episode quantities. Undefined disk or angle fields are JSON `null`. Give each
independent run a distinct output path, and deduplicate identical restart keys
while treating conflicting duplicates as provenance errors.

---

![GitHub logo dark-mode-only](./doc/img/full_project_logo_dark.svg#gh-dark-mode-only)
![GitHub logo light-mode-only](./doc/img/full_project_logo.svg#gh-light-mode-only)

## This is the [ramses](https://github.com/ramses-organisation/ramses/) GitHub repository.

Ramses is an open source code to model astrophysical systems, featuring self-gravitating, magnetised, compressible, radiative fluid flows. It is based  on the Adaptive Mesh Refinement (AMR)  technique on a  fully-threaded graded octree.
[ramses](https://github.com/ramses-organisation/ramses/) is written in  Fortran 90 and is making intensive use of the Message Passing Interface (MPI) library.

### ⬇️ Get the code

Download the code by cloning the git repository using
```
$ git clone https://github.com/ramses-organisation/ramses
```

### ℹ️ Get Support

You can go to the user's guide using [Read The Docs][1].
Please register also to the [mailing list](http://groups.google.com/group/ramses_users).
You can get support on Ramses on the [Github Discussion page](https://github.com/ramses-organisation/ramses/discussions)

### 🛠️ Tools and ressources

To generate idealised initial conditions of galaxies, check out [DICE][5].
To generate cosmological initial conditions, check out [MUSIC][6].

To visualize RAMSES data, we encourage you to use [YT][9], [OSYRIS][7] or [PYNBODY][8].

You'll find a lot of useful ressources, links and news about the Ramses community on https://ramses.cnrs.fr/, a website edited by the French "SNO" Ramses.

## LRD/JWST simulation programme

Production launch caution: `simulation/snrt/runs/simulation_ready_preflight.sh`
supports `--mode physical-production --production-manifest PATH`. It performs
the existing G0 audit, not a simulation or job submission. An approved
`release_record` must bind `executable_asset_id`, `namelist_sha256`,
`approval_id` and `environment_variables` to this exact checkout and launch;
`production_rules.production_status` must be `ready`. Clean source identity,
selected-asset license/provenance and a locked dependency recipe remain
required. Undeclared SNRT/PHASE0/CHIMES environment overrides are rejected.

Native builds declare `backend.runtime="native_ramses"`, compiler and MPI
identities in the environment record and retain the existing hashed
`dependency_files.resolved_lock` recipe. They do not require the P0 JAX
runtime; the JAX profile still checks its pinned versions. The historical
manifest bound to `/gpfs/kjhan/LRD_JWST` is **not** a release record for another
checkout. A mismatched launch is refused before examining that worktree's
Git or assets. Reference-control tests, or a successful Grackle RT/dust-off
run, do not approve physical sources or grant a production release.

For the optional unresolved core-collapse supernova (CCSN) remnant model,
set `use_ccsn_remnant=.true.` in `&STELLAR_ENRICHMENT_PARAMS`. The advanced
namelist editor exposes the switch. In text mode, start from a compatible
hydro template and add `--set use_ccsn_remnant=.true.`. The switch defaults
to off. It requires channel-resolved stellar enrichment with SNII enabled,
a mixed-v5 history, periodic 3D metal hydrodynamics and delayed cooling off.
See the [CCSN runtime record](simulation/snrt/NATIVE_RUNTIME.md#ccsn-thermal-reference-and-amr-momentum-accounting)
for the mixed-AMR and fixed-layout restart comparisons.

Bounded M5 coupled checks use
`simulation/snrt/runs/m5_source_active_dust_chimes_reference.sbatch` with
`M5_CHIMES_BINARY` naming the verified CHIMES-enabled executable.
`M5_SOURCE_PROFILE=effective_population` uses the Kroupa/effective-SSP
mixed-v5 source and empirical Ia contract for this reference test.
Pass `M5_STELLAR_PACKAGE` with a package generated from publisher KL16 Table 7.
The AGN diagnostic profile requires a package built with Chabrier; the
effective-population and cosmological preflight profiles require Kroupa.
The runners check the package history and yield digests before startup.
These truncated source and dust contracts are internal reference controls.
On Grammar, set `M5_CHIMES_BINARY` to the absolute path of the verified
CPU executable and `M5_STELLAR_PACKAGE` to the publisher-derived Kroupa
package directory. The executable uses the sibling `chimes-install`
library and its parent `build-result.txt` record. With those paths set,
submit the four-step AGN-off comparison with the following command.

```bash
M5_CHIMES_BINARY="$M5_CHIMES_BINARY" M5_STELLAR_PACKAGE="$M5_STELLAR_PACKAGE" \
M5_SOURCE_PROFILE=effective_population M5_CHIMES_BACKEND=cpu \
M5_EFFECTIVE_AGN_ENABLED=0 M5_EFFECTIVE_SINK_ENABLED=0 \
M5_EFFECTIVE_NSTEP=4 M5_CAPTURE_FINAL_DUMP=0 M5_VERIFY_RESTART=0 \
sbatch --partition=normal --gres=none --ntasks=2 --cpus-per-task=4 \
  --mem=40G --time=00:40:00 simulation/snrt/runs/m5_source_active_dust_chimes_reference.sbatch
```

Submit from the LagRamses checkout containing the runner and its stellar
group-layout contract. The AGN-off, sink-off profile uses the nine group
edges with the checked stellar photon number and energy. The run directory
records the original package SED, the layout-bound runtime SED, and the
group contract in the input checksum inventory.

This comparison writes zero raw dumps. Its result reports
`AGN_state=disabled_zero_radiative_packets`. Optional `M5_VERIFY_RESTART=1`
runs a separate fixed MPI2 restart comparison with three small checkpoints.
The runner binds each rank's CPU slice and OpenMP threads through
`slurm_rank_bind.sh`.
Use the existing execution record
[`provenance/snrt_m5_radiation_momentum_2026-10-11.md`](provenance/snrt_m5_radiation_momentum_2026-10-11.md)
for actual executable/input hashes, external dependency locations, output
policy, and qualification limits. Do not reuse an RT/dust-off calibration
input or old-root release manifest to claim this coupled profile qualified.
The trace-free 2026-10-12 selected-profile restart check passes 449 datasets
at the unchanged `rtol=1e-12, atol=1e-25`. M_N keeps six physical face-flux
channels separate through reverse MPI exchange, then combines them in fixed
cell-face order; this avoids remap-dependent partial-sum grouping. Shared
faces still supply equal/opposite conservative increments. This bounded
static MPI2 result is not universal AMR/rank-count reproducibility or physical
asset approval. Temporary diagnostic tracing is not part of the live code.

This repository also hosts the HR5 high-redshift SMBH, dual-AGN, and JWST
little-red-dot simulation programme. Its active scientific scope is recorded
in [`docs/lrd_zoom_simulation_design.md`](./docs/lrd_zoom_simulation_design.md).

### External research data

Use `git archive` to prepare the public source bundle. It carries the
[data-use manifest](manifests/native_m5_release_candidate_2026-10-12.json)
with upstream URLs, versions, SHA-256 checksums and conversion instructions
for PARSEC, KL16, Draine D03 and CHIMES. The archive excludes D03 raw optical
tables, the native D03 data includes and reference contracts, and the KL16
lifetime table. Stage source files and regenerate the required tables
locally before building or running a profile that uses them. Apply the
internal-use and redistribution conditions recorded in the manifest.

### Delayed-cooling feedback

`PHYSICS_PARAMS` supports `delayed_cooling_model='first_event_fixed'` (the
default) and `legacy_accumulating`, plus `t_diss` in Myr. The fixed model starts
one cooling-suppression timer at the first SNII/PISN event; later feedback does
not extend its deadline. The timer is stored in the existing `idelay` scalar
as density times remaining Myr, so no additional per-cell array is allocated.
Cell mixing therefore follows the conservative, mass-weighted scalar
approximation, and timer decrement is operator-split with the cooling step.
HDF5 restart headers record the selected model and duration. Checkpoints made
before that identity was added can be resumed only with the explicit
`legacy_accumulating` model.

- `simulation/` contains reproducible configurations, source ledgers,
  analysis tools, test fixtures, and Slurm submission scripts.
- `manifests/` records immutable locations and SHA256 hashes for large assets;
  the assets themselves are not committed.
- `provenance/` records code, build, migration, and external-data provenance.
- `docs/archive/legacy_dualagn_paper3/` preserves the superseded Paper-III
  planning record.
- `docs/lrd_manuscript/` is the placeholder for the future LRD/JWST
  manuscript. The existing `paper/` submodule remains the cuRAMSES companion
  paper workspace.
