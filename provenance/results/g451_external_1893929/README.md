# Uniform accelerations and the relative motion of G451 gas

A constant Newtonian acceleration changes the relative QUMOND force
on the G451 gas even when the density and Newtonian tidal tensor stay
fixed. The response depends on the size of the imposed field. We used
the same QUMOND gas for both force laws. The Newtonian control has
no CDM and cannot predict the response of a live ΛCDM halo.

## Measurement

At each site we averaged the Newtonian field of all the gas over
a sphere of radius four parent cells using gas mass as the weight.
Call the mean vector b. In two separate experiments we added −b or
+b everywhere before evaluating the nonlinear QUMOND flux. The mean
Newtonian acceleration in the sphere then vanishes or doubles. The
density and all its Fourier modes stay fixed. In particular, the
[removal of the longest waves](../g451_mode_forces_1884696/README.md)
changes the Newtonian tidal tensor, while a constant offset preserves it.
The vector b includes the gas inside the aperture. It is a scale for
a numerical experiment, not an estimate from surrounding galaxies.

The projection C = −Σ m r·g / (H² Σ m |r|²) uses proper displacements
from the gas centre of mass and accelerations relative to the mean.
A positive value favours contraction and a negative value favours
expansion. C measures a gravitational term, not the gas velocity.
We used the same 257 cells for each offset at a given site.

| Site | z | Mean field magnitude in units of a₀ | Newtonian C, all offsets | QUMOND C, baseline | QUMOND C, cancelled | QUMOND C, doubled |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| G451 | 58.832 | 0.004664 | −0.001025 | −0.013874 | −0.082730 | −0.009967 |
| G451 | 48.982 | 0.007536 | −0.002240 | −0.024339 | −0.144084 | −0.017556 |
| QUMOND peak | 58.832 | 0.00006281 | 0.017098 | 0.414377 | 0.414495 | 0.414017 |
| QUMOND peak | 48.982 | 0.00011274 | 0.050476 | 0.857982 | 0.858149 | 0.857478 |

At G451 cancelling the mean strengthens an **outward** projection.
Doubling the mean weakens it. In both cases the sign stays fixed across
radii of two, four and eight cells and across the original 2,015 cells.
The opposite signs at the two sites do not establish a difference
between theories. Both signs also occur under Newtonian gravity.

## The same imposed field at both sites

The small response at the peak in the table could reflect the much
smaller applied field. At z = 48.982 the rms variation of the Newtonian
acceleration inside the peak aperture is 0.003598 a₀, much larger than
the local mean. Applying the larger G451 offset at the peak reduces
C from 0.8580 to 0.5044 or 0.5006 for the two opposite directions.
At z = 58.832 the corresponding values are 0.4144, 0.2147 and 0.2133.
Both offsets also reduce the inward projection at radii two and eight.
Comparing only the fractional change of each local mean would obscure
the sensitivity of the peak to a stronger field.

## Verification and limits

Grammar 1893929 finished in 96 seconds on one CPU. The
[analysis](../../tools/g451_external.py) at revision
4e5e167c40107231630c8d8a01d517a241357e6b checked oblique fields of
both signs on plane waves along all three axes. Zero offsets reproduced
the earlier field projections. The Newtonian projection agreed to
within 10⁻¹² in absolute units throughout. The [table](response.json)
lists the applied vectors, residuals and projections. Verify the compact
archive with `sha256sum --strict -c artifacts.sha256`.

The [reference solver](../../tools/peak_uniform_force.py) used a periodic
256³ mesh and two Poisson solves. The calculation did not change the
evolution or produce snapshots. It does not establish AMR force accuracy
in a disc. No stars or rotating discs enter the experiment. It cannot
measure a rotation curve, an RAR residual, or galaxy abundance.
