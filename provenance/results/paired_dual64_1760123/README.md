# Energy corrections and early gas density growth in the ΛCDM control

We compare the same minmod reconstruction at two thresholds for replacing the internal energy density. A secondary comparison uses the earlier sound speed bound on velocity slopes without any replacement. The latter comparison changes the reconstruction as well as the energy treatment. The gas-only Newtonian and QUMOND calculations are unchanged.

## Physical problem and method

The periodic box spans 25 Mpc/h. Each mesh has one finer level over the central quarter of each side. The gas and live CDM start at redshift 49 with the same phases, density and velocity inputs within each resolution. All six new calculations use 60 synchronous steps, the local Lax–Friedrichs flux, minmod slopes, a monatomic ideal gas and the standard ΛCDM background. The test excludes radiative cooling, heating, stellar and AGN feedback, metals, dust and radiation transport. The base force uses FFTW and the refined force uses multigrid. No snapshots or backups were written.

The existing CPU solver carries auxiliary internal energy. The solver compares the conservative internal energy density to β ρ max(|div v| Δx, 3 H Δx)² in code units. Here div v denotes the discrete velocity divergence and H denotes the expansion rate used by the code. Below the threshold, the solver replaces the internal component of the total energy with the auxiliary estimate. For β = 0 only negative values trigger replacement. We use β = 1 to measure sensitivity to the threshold. We have no physical calibration for β = 1.

We measure U by integrating the internal energy density over the disjoint AMR leaves. The integral uses code units. C sums the signed changes in U across the gravity half kick, pressure work on the auxiliary variable, and replacement step. The gravity kick reconstructs the total energy at fixed internal energy. The uncorrected controls check the numerical precision of this subtraction. C measures the net change, so local additions and losses may cancel. The total gas energy E₀ includes kinetic and internal energy at the start. Gravitational work also changes the total gas energy during evolution.

## Measurements at redshift 47

| Base mesh | U/U₀ at β = 0 | U/U₀ at β = 1 | C/U₀ at β = 1 | C/E₀ at β = 1 | Density growth distance |
|---|---:|---:|---:|---:|---:|
| 16³ | 2.17557 | 1.000061 | −1.16707 | −0.05172% | 0.02294% |
| 32³ | 1.34834 | 1.000082 | −0.34709 | −0.01479% | 0.00233% |
| 64³ | 1.08326 | 1.000089 | −0.08306 | −0.00350% | 0.000168% |

The growth vector is the final baryon density contrast minus the initial contrast. We average leaf densities by volume onto a 16³ mesh, interpolate in scale factor and use 1,418 signed modes with 0 < |j| ≤ 7. We divide the norm of the difference between the growth vectors by the β = 0 norm at each resolution. At β = 0 the distance between the 16³ and 32³ growth vectors is 17.43% of the finer norm. The distance falls to 2.87% for 32³ and 64³. The slope-limited and β = 0 growth vectors differ by 2.27% of the β = 0 norm at 64³.

At β = 0 the first nonpositive internal energy before the gravity kick occurs on update 29 for the 16³ mesh and update 57 for the 32³ mesh. On the 64³ mesh all pre-kick minima are positive over 60 steps. The net correction at β = 0 is consistent with roundoff for the 64³ run. The committed states stayed positive throughout the runs. The 16³ and 32³ controls reproduce the entire 28-step uncorrected gas record and stage integrals exactly. At β = 1 the net removal of energy almost cancels the internal energy gained during transport. A nearly constant thermal integral alone cannot validate a thermal history. Keep the production settings unchanged. Do not transfer the result to cooling gas, shocks in galaxy formation, or the separate adaptive zoom.

## Provenance and reproduction

Grammar array 1760056 ran the 16³ and 32³ pairs at 8d54aa5f. Analysis 1760079 checked both against the uncorrected and slope-limited controls. Array 1760088 at 662e77b9 ran the 64³ pair with the same executable as the original 64³ control. The initial analysis 1760096 stopped because no separate high precision mass inventory had been supplied. Slurm cancelled the dependent replay 1760102. Array 1760116 at 24e62479 repeated both new 64³ cases with the particle diagnostic executable from 1759331. Each mass audit checks 121 inventories, counts the two particle mass classes and validates the particle lists. The paired runs reproduce the original density, entropy, initial force and energy records byte for byte. The earlier slope-limited control uses the matching 1759331 inventory.

Job 1760123 at cfd8872e checked the three mesh pairs and reproduced the two smaller mesh results. See [tests](analysis/tests.log), [thermal changes](replay/growth.csv), [density comparisons](replay/vectors.csv) and [per-run measurements](replay/audit.json). The file growth.csv gives values at the stated redshifts. Endpoint quantities in audit.json refer to step 60 or step 28 for the short controls. The field precommit_nonpositive_steps_by_level counts time steps per level, not cells.

Job 1760124 used a real Fourier transform and summed the thermal changes independently within each level before combining levels. Run `sha256sum -c archive.sha256` from the archive root. Run `python3 replay/paired_dual_replay.py` with NumPy on a compute node to verify the 20 epoch records and the 100 growth distances from the compact records. The separate mass and IC checks require the original files. The original input manifests refer to uncompressed logs under `/gpfs/kjhan/RAR_QUMOND`. The compact records store the initial gas field, the brackets of each epoch, all stage integrals and the endpoint integral.
