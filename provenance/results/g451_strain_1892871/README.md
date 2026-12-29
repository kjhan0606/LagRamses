# Directional expansion of the G451 gas

We find no physical contraction along any principal axis at any of
the sampled positions, epochs or offsets. The ΛCDM gas approaches
contraction more closely than the QUMOND gas in the region selected
from the ΛCDM parent. The difference already exists at redshift 99.
The two zooms differ in initial perturbations, expansion history,
matter content and gravity.

## Smallest principal rate in units of H

Each entry gives the minimum over all sampled positions. Offsets
are in level 12 cells. The two extrema need not share a location.

| Redshift | ΛCDM 1 | ΛCDM 2 | ΛCDM 4 | QUMOND 1 | QUMOND 2 | QUMOND 4 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 99.000 | 0.72778 | 0.76387 | 0.80548 | 0.99996 | 0.99996 | 0.99996 |
| 84.471 | 0.69385 | 0.73267 | 0.77033 | 0.99960 | 0.99960 | 0.99960 |
| 71.082 | 0.57799 | 0.64034 | 0.70981 | 0.99893 | 0.99893 | 0.99893 |
| 58.832 | 0.43386 | 0.50424 | 0.60077 | 0.99755 | 0.99755 | 0.99755 |
| 48.982 | pending | pending | pending | 0.99508 | 0.99508 | 0.99508 |

At redshift 58.832 the QUMOND gas expands faster in volume than
the Hubble flow throughout the sample. Yet 6,128,821 of 6,729,600
positions have a principal rate below the Hubble rate at every
offset. The minimum stays positive. Slower expansion along one
direction does not imply collapse. The minimum in ΛCDM is sensitive
to the spacing of the differences. Neither statistic constrains
smaller scales, unresolved shocks or events between outputs.

## Definition and selection

An expanding gas element can become thinner along one direction.
For the peculiar velocity $\mathbf v$ and comoving coordinate
$\mathbf x$, the symmetric part of the physical velocity gradient
in units of the Hubble rate is

$$
S_{ij}=\delta_{ij}+
 \frac{\partial v_i/\partial x_j+\partial v_j/\partial x_i}{2aH}.
$$

An eigenvalue below unity means slower separation than the Hubble
flow. A negative eigenvalue means contraction along a principal
axis. The trace gives the fractional rate of volume change in units
of $H$. A negative trace means decreasing physical volume. Rigid
rotation drops out of the symmetric part.

We used the same 2,014 parent cells as the [divergence measurement](../g451_compression_1891173/README.md).
We centred differences on level 12 and required both neighbours at
offsets of one, two, and four cells along every axis. The sample covers
6,729,600 fixed comoving positions. The cells belong to one environment
selected in the collisionless ΛCDM parent. The analysis follows neither
individual fluid elements nor the entire padded mask of the
[gas tracer](../g451_tracer_1891778/README.md).

At redshift 99 we used velocities from the gas initial conditions.
At later epochs we divided the gas momentum density by the gas
density. We used the nominal comoving box width of 25 Mpc/h for
the cell spacing, as in the [tracer velocities](../g451_tracer_flow_1891897/README.md).
The code uses 3.08 × 10²⁴ cm per Mpc for length and time conversions.
The factor cancels in the velocity. The check against the earlier
divergence uses the earlier physical cell width from the snapshot
reader. We compare the minimum, maximum, mean and rms of the divergence
and the peak gas density at each spacing. The two length conventions
give the same signs for the peculiar divergence.

## Reproduction

The [analysis](../../tools/g451_strain.py) tests rigid rotation, shear
with positive volume expansion, and contraction along three axes.
The test crosses the boundaries between parent cells. The sum of
the eigenvalues must reproduce the trace of the symmetric tensor.
In [rates.json](rates.json), each scale gives counts and gas mass
fractions for zero to three negative eigenvalues. The five entries
under `at_all_scales` give the intersection over all three offsets for
at least one, at least two, and all three negative eigenvalues, a
negative trace, and a minimum eigenvalue below unity. The direction
of the eigenvector can change with offset. No intersection requires
persistence between epochs.

Future pairs use only positions with complete stencils in both
simulations. For finer leaves the code sums the mass and momentum
within each level 12 cell before computing a velocity. Where a
coarser leaf covers the location, the code excludes the unresolved
stencil and records the missing coverage. Coarsening the analysis
does not test numerical convergence of the underlying simulation.

Grammar job 1892871 completed in 471 seconds on one CPU. The job
verified both initial fields and seven saved outputs and produced
no snapshots. Verify the compact archive with
`sha256sum --strict -c artifacts.sha256`. The [input list](pairs.txt)
labels the unpaired QUMOND output explicitly.

The following analysis jobs were pending at registration. Each waits
for the existing comparison to succeed. No hydrodynamic job depends
on the new measurements.

| Job | Required job | Fields |
| --- | --- | --- |
| 1892997 | 1890162 | Both zooms at redshift 48.982 |
| 1892998 | 1890199 | Both zooms at redshift 39 |
| 1892999 | 1892430 | Matched Newtonian and QUMOND gas at step 160 |

Only the last comparison holds the initial gas and background fixed.
