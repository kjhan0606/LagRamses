# Adding density and velocity perturbations to the same initial gas

Long waves raise the ratio of gas specific angular momentum in the
baryon-only QUMOND input to that in the ΛCDM input for every full trace
in this experiment. The ratio stays below unity. These are measurements
at z = 99, before either gravity solver advances the gas.

| Trace | Original Q/Λ | Median with added waves | 16th–84th percentiles | Median Q rotation of the vector | Median ΛCDM rotation |
| --- | ---: | ---: | ---: | ---: | ---: |
| 434 | 0.00175 | 0.0676 | 0.0389–0.1472 | 89.1° | 66.4° |
| 451 | 0.00723 | 0.0594 | 0.0274–0.1016 | 83.5° | 52.9° |
| 470 | 0.00789 | 0.0466 | 0.0259–0.0759 | 77.4° | 29.5° |

Each angle compares one model with its own unperturbed vector. Each
ratio uses the two magnitudes for the same draw and sign. In the
[inner selections common to all five centres](../zoom_inner_origins_1804608/)
the median ratios are 0.0214, 0.0153 and 0.0264. The ratio increases
for 64, 64 and 63 of the 64 signed cases, respectively. Small initial
vectors can be especially sensitive to perturbations.

## Design

Grammar 1805331 read all traced level-12 gas cells in the three original
zooms. It added the same Gaussian phases for both models and all three
regions. The perturbations sample the 137,052 Fourier vectors of an
800 comoving Mpc/h periodic volume with 0.01 ≤ k < 2π/25 h/Mpc.
The signed GR baryon density and velocity transfers and normalization
match the corresponding zoom. Each region uses continuous coordinates
centred on its translated footprint. We place the footprint midpoint
in the original 25 comoving Mpc/h tile. This is one choice of embedding
across the original periodic boundaries.

For each of 32 independent draws we use both signs of the same modes.
The 64 values describe the spread under these perturbations. They are
paired and the three regions share a common realization. We add density
contrasts and peculiar velocities separately, recompute the mass centre
and bulk velocity, and include their product in the momentum. Compared
with changing velocities alone, varying the mass weights changes the
vector by less than 0.07% of the total rms shift in every full trace.
The density change can still affect the subsequent forces.

## Verification and limits

The calculation interpolates the long waves using Chebyshev nodes. It
sums over the original fine gas cells by applying the transposed
interpolation operator to their masses, velocities and momenta.
The original angular momentum vectors agree with the [direct
measurements](../zoom_inner_spin_1805225/). Increasing the number of
nodes from eight to eleven per axis changes the vector by less than
6 × 10⁻⁸ proper kpc km/s for the full traces. Direct plane-wave sums
check sampled nodes. A bound based on the density curvature verifies
positive gas density. At fixed weights the rms over Gaussian phases
agrees with the [independent lattice calculation](../zoom_spin_lattice_1805300/)
within its truncation bound in all six cases.

The perturbations change only the initial gas in a local calculation.
The experiment does not regenerate the CDM particles, evolve the gas,
or repeat halo selection in a larger box. A periodic extension of the
25 comoving Mpc/h realization would also need additional short waves
between its harmonics. The distribution here is conditional on the
chosen gas locations and short waves. The signed draws are reproducible
using revision a5991b184. The [table](pairs.csv) gives every measurement
and the [summary](summary.txt) includes the controls.
