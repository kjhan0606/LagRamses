# Relative gravity of the gas and dark matter in G451

In ΛCDM, gas and dark matter both contribute to an inward relative
acceleration of the tagged gas. CDM accounts for about 87 per cent of
the total projection. At the same three redshifts, the gas distribution
in the QUMOND zoom gives an outward projection even under Newtonian
gravity. QUMOND increases its magnitude by factors of 24.3, 17.9 and
13.4. These ratios refer to a signed average over one region. They do
not describe individual accelerations or rotation speeds.

## Results on the 256³ mesh

| Redshift | ΛCDM gas | ΛCDM dark matter | ΛCDM total | Newtonian field of QUMOND gas | QUMOND | Native QUMOND |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 84.471 | 0.002300 | 0.016461 | 0.018761 | −0.0001204 | −0.002925 | −0.002925 |
| 71.082 | 0.002814 | 0.019308 | 0.022121 | −0.0002943 | −0.005264 | −0.005262 |
| 58.832 | 0.003483 | 0.022976 | 0.026459 | −0.0007321 | −0.009809 | −0.009804 |

The sign difference between the cosmologies persists when we apply
the Newtonian equation to the gas alone in each output. It therefore
cannot identify the gravity law. The [long-wave test](../g451_mode_forces_1884696/README.md)
also found that the sign in fixed apertures depends on the large-scale
density field. No inference about repulsive gravity follows from an
outward relative acceleration. Both regions continue to expand in
proper coordinates.

The [Newtonian gas control](../g451_fixed_1891706/README.md) asks
a separate question. It will evolve the same initial gas under the
same background as QUMOND. The static Newtonian column above uses
gas already evolved under QUMOND. It cannot predict the differences
in collapse times or the fraction of gas that will form bound objects
proposed in the [Paper IV discussion](../../g451_nature_astronomy_direction_2026-12-30.md).

## Measurement

G451 provides three pairs of outputs at the same scale factors.
The elapsed proper times differ. The two runs use the same initial
mask but different gas densities and velocities. We follow all the
gas tagged in that mask, including its buffer. No star or sink has
formed. The [tracer analysis](../g451_tracer_1891778/README.md)
explains which material we can follow.

For each gas element let $\mathbf r$ be its displacement from the
tracer centroid and $\mathbf g$ its peculiar gravitational acceleration
relative to the mean for the tracer. Angle brackets denote averages
weighted by tagged mass. We report

$$
C_g=-\frac{\langle\mathbf r\cdot\mathbf g\rangle}
             {H^2\langle r^2\rangle}.
$$

A positive value means that peculiar gravity opposes expansion on
average. Local collapse can occur even when the projection is negative.
The denominator uses the Hubble rate of each model and the
[measured second moment](../g451_tracer_flow_1891897/README.md)
of the tracer. The moment includes the volume within each native leaf.

We reconstruct all fields from the mass at each output. This avoids
assuming that the force saved by an integrator was evaluated at the
instant it wrote the density. We sum gas masses over leaves and assign
the live CDM particles to periodic cell centres by cloud in cell.
The same particle positions enter both mesh sizes. We subtract the
mean of each density field. In code units its Poisson source is
$1.5\,\Omega_{\rm m}a(\rho-\bar\rho)$, where densities are expressed
in units of the cosmic mean total matter density. In ΛCDM we solve
separately for gas, CDM and their sum. In QUMOND we solve first for
the Newtonian field of the gas and then for the modified field with
the [periodic solver](../../tools/peak_uniform_force.py). The latter
uses the simple interpolation function with $a_0=1.2\times10^{-10}$
m s$^{-2}$ and no imposed external field.

The reconstructed acceleration is constant within a cell. We use
the first moment of tagged mass within each cell to preserve the
native positions in the numerator. Neither mesh resolves all the
structure of the refined simulation. Changing the analysis mesh
tests the projection only. It cannot establish convergence of the
hydrodynamic evolution.

## Verification

Repeating the reconstruction on a 128³ mesh gives the same signs.
Relative to the 256³ values the total projection changes by less than
2 per cent in ΛCDM and 0.15 per cent in QUMOND. The QUMOND projection
on the 256³ grid agrees with the [native measurement](../g451_moments_1892394/README.md)
to within 0.05 per cent. This is a test of a single average over a
large region. Errors in individual refined cells can cancel in the
average. We do not estimate local force errors at refinement boundaries.

Grammar job 1892697 completed in 239 seconds using one CPU and no
new snapshots. The [analysis](../../tools/g451_paired_force.py)
checked periodic deposition, plane waves, cell coverage, mass, tracer
centroids and additivity of the Newtonian projections. All relative
Poisson residuals were below 3 × 10⁻¹². The first attempt, 1892666,
stopped because two rounded header densities in the QUMOND run implied
a formal CDM fraction of −2.43 × 10⁻⁸. The revised check requires
exactly zero particles in this model and compares the density ratio
to unity within 10⁻⁷.

The [full table](paired.json) includes both meshes and the expansion
rates. Run `sha256sum --strict -c artifacts.sha256` here to verify
the compact archive. The input and source manifests refer to the
original job directory and the archived simulation outputs.
