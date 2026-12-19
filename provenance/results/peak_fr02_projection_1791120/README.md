# Angular coverage and refinement in the NGC 2403 force calculation

[Figure](crossing.pdf) · [Projection measurements](projection.csv) ·
[Acceleration estimators](../peak_fr02_cross_read_1791085/windows.csv)

We compare two static solutions for each of the same [NGC 2403
profiles](../peak_fr02_amr_1789450/). Each model uses either the
original mesh or the [restricted mesh](../peak_fr02_cross_read_1791078/).
Only the finest x boundaries move. In the restricted case they cross
the two outer rings. The baryon plus NFW prediction adds the same
prescribed halo to the Newtonian baryonic acceleration on each mesh.
QUMOND uses two Poisson solves on that mesh. Neither prediction fits the
observed speeds.

For each ring the model circular speed is the square root of the
inward radial acceleration times radius. To isolate numerical effects,
we assign a circular velocity even where the mesh breaks axisymmetry.
At fixed inclination and position angle, a circular projection gives
a line-of-sight velocity proportional to the cosine of the in-plane
angle from the major axis. With uniform angular coverage within the
mask and equal velocity errors, least squares weights the circular
speeds by that cosine squared. The code compares the angular convolution
with direct line-of-sight fits at 60° inclination. It also checks
diameters against opposite-ray accelerations in the earlier calculation.

For radii 1.77, 2.18 and 2.57 kpc, subtract the line through the outer
two points in log radius and log acceleration from the middle value.
Let C be this contrast for QUMOND minus the contrast for baryons plus
NFW. The figure gives ΔC on restricting the mesh, in units of 0.001 dex.
Each row has a different vertical range. The two columns vary the
stellar mass-to-light ratio. Each pair of wedges covers two opposite
45° sectors centred on the major axis. The full-ring estimate also
weights projected circular speeds and differs from a median of radial
accelerations.

The table gives the maximum absolute change divided by the absolute
original C at the **same orientation**, over 1024 axes spanning 180°.
These are sensitivities to the refinement layout. They cannot bound
the error relative to a continuum solution.

| Stellar M/L | Finest spacing (pc) | Opposite points | Two sectors | Full ring |
|---|---:|---:|---:|---:|
| 0.5 | 125 | 156.68% | 41.75% | 3.38% |
| 0.5 | 62.5 | 81.63% | 18.44% | 4.12% |
| 0.5 | 31.25 | 44.73% | 6.46% | 1.75% |
| 0.7 | 125 | 294.33% | 49.70% | 7.11% |
| 0.7 | 62.5 | 150.44% | 24.71% | 3.26% |
| 0.7 | 31.25 | 81.93% | 9.30% | 2.04% |

Only the coarsest diameters at stellar M/L = 0.7 change sign, for 141
of the 1024 axes. These angles are correlated samples of a single disc.
The largest change in the full-ring QUMOND speed on the finest mesh is
0.077 km/s. At that spacing, the full-ring |ΔC| stays below 0.000058 dex,
or 0.004 times the smallest [pilot uncertainty](../peak_disc_error_1781493/)
for the original triplet. That uncertainty provides a scale only. It
does not describe an observation with restricted angular support.
The full-ring shifts need not decrease at every refinement step.

The largest change in the full-ring or wedge ΔC on doubling the angular
sampling from 1024 to 2048 at the common angles is below 5.3e-7 dex.
A single diameter has no angular quadrature at a fixed angle. The test
cannot bound extrema between sampled angles. On future zoom outputs,
record the actual angular coverage of the gas tracers and repeat the
fits at common physical radii on each mesh. A small change in a complete
annulus need not apply to a major-axis measurement.

This experiment does not include beam convolution, orbital streaming,
pressure support, or a fitted warp. It cannot select a gravity law from
observations. NGC 2403 is a pilot galaxy. The static periodic calculation
does not demonstrate convergence in a forming galaxy.

Grammar 1791120 used revision 280df674. The 125 and 62.5 pc rows match
[1791108](../peak_fr02_projection_1791108/) byte for byte. The script
records the parent directories in parents.txt and hashes the force-plane
manifests. The raw planes stay on Grammar.
