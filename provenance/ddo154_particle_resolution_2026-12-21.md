# Particle sampling and radial forces in a DDO 154 analogue

## Scope

The [initial particle census](calibrated_cdm_particle_census_2026-12-19.md)
counts particles in fixed volumes. Here we ask how many particles of
the same mass a DDO 154 halo would contain, and how much noise they
would add to the [measured combinations of accelerations](ddo154_acceleration_2026-12-21.md).
The halo is spherical, static and sampled independently. The gas
and stellar fields stay fixed. These assumptions omit halo response,
substructure, correlated particle loads, gas dynamics and stellar
sampling. Only the Newtonian halo contributes to the sampling noise.
The forecast cannot certify the accuracy of a lagRamses force or
the membership of an evolved halo.

We use the same particle mass from the two archived L14 pilots,
[1790840](results/peak_common_volume_1790840/summary.json) and
[1790843](results/peak_common_volume_1790843/summary.json). An extra
initial level at fixed cosmology and box size divides that mass by
eight. Refining only the force mesh leaves the particle mass unchanged.
We truncate each [photometric halo](results/ddo154_photometric_halo_20261203/README.md)
at its own R200c. We multiply the total equivalent mass by the dark
fraction used in those profiles. This preserves their convention
while testing particle masses from the zooms.

## Force calculation

At fixed halo mass M, integrate the force of a single particle around
each complete ring. Let K be the vector of inward radial accelerations
per unit particle mass. For independent positions and equal masses m,
the mean and covariance of the force are

    mean = M E[K]
    covariance = M m (E[K Kᵀ] − E[K] E[K]ᵀ).

This treats M/m as a continuous effective count for the forecast.
Each particle affects every radius. We project the full covariance
along the archived weights for the shared disc and mesh. We keep
the weights fixed even when the noise changes. The comparison uses
the original unsmoothed halo contribution to the difference between
QUMOND and Newtonian baryons plus NFW. The two prescriptions use
the same baryon distribution in each comparison.

For a test of the spatial scale we use Plummer softening with lengths
equal to the z = 0 widths of cells at levels 19 to 22 in a 100 Mpc/h
box. These lengths do not describe the exact AMR response. The
[code](tools/ddo154_particle_noise.py) evaluates the azimuthal integral
using complete elliptic integrals. It checks the kernel by direct
summation, and the angular mean by differentiating the potential of
a softened spherical shell. We repeat the integration over radius
and polar angle at two quadrature orders. The unsoftened limit of
the mean is the ordinary spherical mass formula.

## How much mass would the particles resolve?

[Grammar 1798088](results/ddo154_particle_noise_1798088/summary.json)
gives the following expected counts in millions over the 18 halo
assignments. The observation columns count particles in spheres
whose radii are the innermost and outermost Iorio measurements.

| Initial level | Particle mass (solar masses) | Within R200c | Within 1.175 kpc | Within 7.639 kpc |
|---|---:|---:|---:|---:|
| 14 | 24,775 | 0.403–0.815 | 0.0053–0.0119 | 0.086–0.172 |
| 15 | 3,097 | 3.23–6.52 | 0.042–0.095 | 0.690–1.377 |
| 16 | 387 | 25.8–52.2 | 0.338–0.760 | 5.52–11.02 |

The [counts at every radius](results/ddo154_particle_noise_1798088/counts.csv)
give 1.08–2.35 million particles at L16 within 2.350 kpc, the first
ring entering the matched statistic. A million particles within
R200c, a million inside the outermost measured radius and a million
at every radius are different requirements. The last one would
require L17 across this set of haloes. We do not impose that last
condition. Counting dark particles inside a sphere does not measure
the number of bound stellar particles. Baryon-only QUMOND has no
dark particles to count.

## What accuracy does that count buy?

For each disc, mesh and halo choice we combine the dispersion and
the shift of the mean in quadrature. We divide by the absolute
difference of the two smooth predictions. The table gives the largest
ratio in per cent across those choices, including both sets of weights
for the two matched pairs. The [full results](results/ddo154_particle_noise_1798088/forecast.csv)
also give the contributions separately and include weights for the
other two radial statistics.

| Softening length (pc) | L14 | L15 | L16 |
|---|---:|---:|---:|
| 283.2 | 23.4 | 21.7 | 21.5 |
| 141.6 | 14.5 | 8.7 | 7.6 |
| 70.8 | 15.0 | 5.8 | 3.0 |
| 35.4 | 16.9 | 6.0 | 2.2 |

At 283 pc the mean shift remains important even at L16. For L14
the dispersion rises as the softening length decreases. The two
errors have different causes. Increasing particle count alone does
little for a systematic force bias. Conversely, reducing the
softening length at fixed mass need not improve a measured contrast.
The two quadratures agree within 6.8 × 10⁻⁷ in each covariance
entry normalized by the two marginal standard deviations. This
checks the integration only. The earlier job 1798086 stopped before
integration because a loop variable shadowed the quadrature function.

## Uniform periodic mesh

We test one of these comparisons with a [particle mesh calculation](tools/ddo154_particle_mesh.py).
We choose the nominal SPARC halo and the thicker gas disc on the
64 kpc, 1024³ baryonic grid. We fix the two-pair weights derived for
independent velocity errors and a shared baryon model. The smooth
model gap is 0.3490 times the expected observational standard deviation.
We only change how we evaluate the halo contribution. We use the
azimuthal **mean** of the particle force. The archived baryon and
QUMOND values use the **median**. A spherical halo adds the same
force at every azimuth in the continuum. These summaries need not
agree in a noisy realization.

We truncate the halo at 15 kpc for this experiment. Exterior spherical
shells make zero contribution to the mean isolated Newtonian force
on these rings. The truncation omits their fluctuations and changes
periodic images. The smaller and larger boxes span 36.24 and 72.49 kpc.
Each sample has fixed total mass. We repeat the same 96 independent
draws on every mesh. We also estimate the mean and dispersion from
16 scrambled Sobol integrations of 524,288 positions each.

We use cloud-in-cell mass assignment, a seven-point Laplacian, the
[fourth-order gradient](../poisson/force_fine.f90) and trilinear
interpolation to the disc plane. To avoid solving separately for each
random draw we scatter the radial weights through the transpose of the
interpolation and gradient. The inverse Laplacian is symmetric. A single
[cosine transform solve](tools/ngc2403_fr02_periodic_boxes.py) per grid
therefore gives the contribution per unit mass at any particle position.
Only the measurement response needs reflection symmetry. We check the
normalization and sign against independent forward FFT calculations
on a full cube with asymmetric particle configurations.

[Grammar 1798099](results/ddo154_particle_mesh_1798099/summary.json)
used 273,562 particles per realization within 15 kpc. The full-cube
checks gave absolute differences below 1.4 × 10⁻¹⁵ in the weighted
observable. The table uses the smaller box throughout. Values are
percentages of the 0.3490 model gap. The bias is the mean change
of the halo statistic relative to the analytic isolated halo. The
last two columns extrapolate the sampling variance at fixed halo
mass and fixed force mesh. Only the L14 mass was sampled in the
[96 realizations](results/ddo154_particle_mesh_1798099/samples.csv).

| Cell width (pc) | Mean shift ± integration error | Sample SD | Integrated SD | L15 rms | L16 rms |
|---|---:|---:|---:|---:|---:|
| 283.2 | −1.703 ± 0.011 | 9.21 | 8.53 | 3.46 | 2.01 |
| 141.6 | −0.478 ± 0.025 | 10.84 | 10.25 | 3.66 | 1.37 |
| 70.8 | −0.042 ± 0.065 | 11.73 | 11.60 | 4.10 | 1.45 |
| 35.4 | −0.047 ± 0.079 | 12.66 | 12.81 | 4.53 | 1.60 |

The integration error is the standard error across the 16 scrambles.
Doubling the box shifted the mean by about 0.042 percentage points
at the three coarser spacings. At 70.8 pc and below we cannot assign
a reliable sign to the small bias from this experiment. At 283 pc
the Plummer calculation for this same disc and nominal halo gave
a shift of −11.43% of the gap. The mesh gives −1.70%. Equating a
Plummer length with one cell would overestimate the bias in this case.

## Implication for zoom selection

We recommend testing two initial particle masses at the same local
force resolution. A useful trial would compare L15 with L16 at
about 71 pc, then halve the cell width at fixed particle mass.
Improvement in the mean alone would be insufficient. Measure the
change of the signed statistic, count particles in the evolved
object, and check contamination by the heavier particles. A single
static grid cannot establish a required AMR level. The numerical
errors here are small compared with the observational uncertainty
of the chosen DDO 154 statistic.

For a million **stellar** particles, the earlier [estimate using
the IC headers](results/peak_pilot_sampling_1775932/README.md)
places DDO 154 at L16 or L17 for mass-to-light ratio 0.5 and no mass
return, depending on how many birth units share one particle.
NGC 2403 and NGC 7793 pass that illustrative count at L14 even
for four units per particle. That estimate uses the nominal header
conversion. Here we use the recorded [snapshot units](tools/ramses_snapshot_units.py)
for the dark particle mass (24,775 versus 24,891 solar masses with
the header convention). The two levels in this recommendation refer
to a DDO 154 analogue. They do not set a universal resolution for
the sample. No larger ICs or cosmological restarts were launched.

To reproduce the calculations from the lagRamses root on Grammar,
use the two archived input revisions.

```sh
sbatch provenance/tools/ddo154_particle_noise.sbatch "$(cat provenance/results/ddo154_particle_noise_1798088/revision.txt)"
sbatch provenance/tools/ddo154_particle_mesh.sbatch "$(cat provenance/results/ddo154_particle_mesh_1798099/revision.txt)"
```
