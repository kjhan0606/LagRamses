# Does the tagged gas velocity predict the change in radius?

The [G451 tracer analysis](../g451_tracer_1891778/README.md) measured
the rms distance of the tagged gas from the moving mass centroid.
The calculation here uses velocities to check whether the shift in
comoving radius has the same sign and a similar magnitude. The tracer
covers the full initial high-resolution region, including the buffer.
No stars or sinks formed during the sampled intervals.

## Velocity and position

Let $R$ denote the proper rms radius, $\mathbf r$ the proper displacement
from the centroid and $\mathbf u$ the peculiar velocity relative to the
mass-weighted mean. For a conserved collection of gas elements,

$$
\frac{d\ln(R/a)}{d\ln a}
=\frac{\langle\mathbf r\cdot\mathbf u\rangle}{H\langle r^2\rangle}
=\mathcal D-1.
$$

Each weight is the tracer mass in a leaf cell. We model the gas as
uniform within the cell and use the cell velocity throughout. A cell
of proper width $d$ contributes $d^2/4$ to the mean squared distance
in addition to the squared distance of the centre. Subtracting the
centroid eliminates uniform translation. Rotation about the centroid
does not change the rms radius. The [analysis](../../tools/g451_tracer_flow.py)
tests translation, rotation, a flow proportional to radius and the
variance of a uniform cube.

We repeated the velocity measurement using cells in which at least
99% of the gas mass came from the initial selection. We recomputed
the centroid for the restricted sample at each output. The cut tests
sensitivity to mixing near the edge. Only the calculation using all
tagged mass follows a conserved sample.

| Redshift | Model | D for all tagged gas | D for cells with tracer fraction ≥ 0.99 | Tagged mass excluded (%) |
| ---: | --- | ---: | ---: | ---: |
| 99.000 | ΛCDM | 0.989658 | 0.989658 | 0.000 |
| 84.471 | ΛCDM | 0.987818 | 0.987580 | 2.927 |
| 71.082 | ΛCDM | 0.985494 | 0.985080 | 4.106 |
| 58.832 | ΛCDM | 0.982497 | 0.981883 | 4.956 |
| 99.000 | QUMOND | 1.000046 | 1.000046 | 0.000 |
| 84.471 | QUMOND | 1.000399 | 1.000398 | 1.054 |
| 71.082 | QUMOND | 1.001018 | 1.001016 | 1.749 |
| 58.832 | QUMOND | 1.002238 | 1.002231 | 2.895 |
| 48.982 | QUMOND | 1.004320 | 1.004310 | 4.435 |

A value of $\mathcal D$ above zero denotes expansion in proper
coordinates. Unity corresponds to pure Hubble expansion. The
interval comparison integrates $\mathcal D-1$ by the trapezoidal
rule in $\ln a$ at the saved epochs, including the initial conditions.
We compare the integral with the logarithm of the measured ratio of
comoving radii. Sparse sampling of the velocity, finite-volume
transport of tracer mass and the cell representation of the velocity
can all enter the difference. The comparison cannot establish
convergence with resolution or time step.

| Model | Measured change in ln(comoving radius) from z = 99 to 58.832 | Integral from velocities | Measured minus integral |
| --- | ---: | ---: | ---: |
| ΛCDM | −0.0069290 | −0.0070223 | +0.0000933 |
| QUMOND | +0.0004953 | +0.0004589 | +0.0000364 |

Every common interval has the same sign in the radius and velocity
measurements within each model. At redshift 58.832 both tracer
distributions still expand in proper units. The cut on tracer fraction
leaves the ordering relative to the Hubble flow unchanged at all
sampled epochs. The last QUMOND row has no ΛCDM partner yet.
The expansion rates already differed at redshift 99, so a comparison of
the two zooms cannot isolate the force law.

## Length convention

The first analysis job, 1891848, stopped at the first evolved snapshot.
The tracer archive uses the declared side length of 25 comoving Mpc/h
at every epoch. Converting the snapshot length from centimetres with
the standard parsec gave a radius 0.184% smaller. The
[unit routine](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/cuRamses/units.f90#L16-L24)
uses $3.08\times10^{24}$ cm per Mpc for both length and time. The
ratio gives the expected peculiar velocity unit of $100\,L_{\rm box}/a$
km/s for a numerical box size in comoving Mpc/h.

Job 1891897 explicitly checked both conversions in each snapshot.
We evaluate $H\mathbf r$ using the declared box size and the expansion
history in the snapshot. The same convention applies to the initial
grid. The tracer masses and radii must match the archived measurements
to a relative tolerance of $2\times10^{-7}$. The archived fractional
radius changes use comoving coordinates throughout and need no
correction. The analysis leaves the simulation outputs unchanged.

## Reproduction

The [manifest](snapshots.txt) identifies the seven snapshots, including
the later QUMOND-only output. The [initial fields](selected.sha256)
include both gas masks, densities and all three velocity components.
The [measurements](rates.json) include the mass, radius, velocity,
expansion rate and interval residuals. Verify the compact files with
`sha256sum --strict -c artifacts.sha256`.
