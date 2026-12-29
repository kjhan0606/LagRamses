# Relative gravity and the motion of the tagged gas in G451

Does gravity oppose the excess expansion of the tagged gas? In the four
QUMOND outputs the mass-weighted projection of relative gravity points
outwards. The sign holds for the entire tagged region and for cells in
which the original material supplies at least 99 per cent of the gas
mass. The statistic describes the region as a whole. A positive mean
outward component allows local contraction.

## Definitions

The initial tag covers the high-resolution mask, including the buffer.
We weight each leaf by the product of tracer density and volume. We
subtract the weighted mean position, velocity, and acceleration. Let
$\mathbf r$, $\mathbf v$, and $\mathbf g$ denote the resulting proper
displacement, peculiar velocity, and peculiar gravitational acceleration.
A uniform acceleration cancels exactly. The gas supplies two measurements,

$$
\mathcal D = 1 + \frac{\langle\mathbf r\cdot\mathbf v\rangle}
{H\langle r^2\rangle}, \qquad
C_g = -\frac{\langle\mathbf r\cdot\mathbf g\rangle}
{H^2\langle r^2\rangle}.
$$

The second moment of position includes the variance of a uniform cube
within each leaf. The velocity and acceleration are cell averages.
$\mathcal D=1$ describes expansion with the Hubble flow. A negative
$C_g$ means gravity increases relative outward motion on average.
The sign alone gives no criterion for binding or centrifugal support.

| Redshift | $\mathcal D$ | $C_g$ for all tagged gas | $C_g$ for the 99 per cent cut |
| ---: | ---: | ---: | ---: |
| 84.471 | 1.000399 | −0.002925 | −0.002918 |
| 71.082 | 1.001018 | −0.005262 | −0.005251 |
| 58.832 | 1.002238 | −0.009804 | −0.009776 |
| 48.982 | 1.004320 | −0.017086 | −0.017048 |

The 99 per cent cut changes the sample over time. We use the full tag
for comparisons across epochs. The [earlier aperture test](../g451_mode_forces_1884696/README.md)
used fixed positions and a coarser grid. Here the [analysis](../../tools/g451_moments.py)
uses the accelerations stored on the native leaves, including material
advected out of the initial mask.

## Check against velocity changes

Take supercomoving time $d\tau=H_0\,dt/a^2$, comoving displacement
$\mathbf x$ in box units, and $\mathbf u=d\mathbf x/d\tau$.
The code uses $\mathcal H=a^2 H/H_0$. In code units the two
projections above use $\mathbf x$, $\mathbf u$, the stored force
$\mathbf f$, and $\mathcal H$. For a conserved tracer the derivative of
$J=\langle\mathbf x\cdot\mathbf u\rangle$ contains the kinetic term
$\langle u^2\rangle$, the gravitational term
$\langle\mathbf x\cdot\mathbf f\rangle$, and other forces such as gas
pressure. All vectors refer to the centre of mass of the tracer.

We integrated each of the first two terms by the trapezoidal rule.
The remainder equals the measured change in $J$ minus both integrals.
All entries below are in supercomoving code units.

| Steps | Measured change | Kinetic integral | Gravity integral | Remainder |
| --- | ---: | ---: | ---: | ---: |
| 160 to 320 | 2.779e−8 | 1.278e−11 | 2.931e−8 | −1.535e−9 |
| 320 to 480 | 6.140e−8 | 8.371e−11 | 6.479e−8 | −3.469e−9 |
| 480 to 621 | 1.169e−7 | 3.701e−10 | 1.220e−7 | −5.512e−9 |

The gravity integral has the observed sign in each interval and
exceeds the measured change. Sparse sampling, pressure forces, tracer
transport, and numerical errors can enter the remainder. The comparison
cannot determine a pressure force or establish numerical convergence.

## Checks and controlled comparison

Grammar job 1892394 completed in 105 seconds with no new snapshots.
The first attempt 1892379 stopped before the measurement because the
GRAFIC reader was absent from the staged files. The corrected runner
checks the imports before reading the snapshots.

For each output, the code matches the last published field at the
checkpoint time and preceding update number. The volume-weighted
rms of the stored force agrees with the solver log to a relative
tolerance of $10^{-10}$. The [velocity analysis](../g451_tracer_flow_1891897/README.md)
provides independent checks of the mass, radius, and expansion rate.
The [results](moments.json) contain the raw moments and interval
integrals. Verify the compact archive with `sha256sum --strict -c artifacts.sha256`.

The baryon-only Newtonian control 1891724 was pending at submission of
the paired analysis 1892430. The latter requires successful completion
of the former. The [runner](../../tools/g451_moments.sbatch) checks the
matched executable, input files, time, background, and absence of
particles, stars, and sinks. The comparison uses step 160 only and
cannot identify a difference between the two gravity laws at later
times. The Newtonian control and the separate ΛCDM zoom answer different
questions.
