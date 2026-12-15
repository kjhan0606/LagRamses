# Which part of a rotation-curve bend requires the QUMOND field solve?

Pass `--field-split` to [rar_zoom_cutout_compare.py](tools/rar_zoom_cutout_compare.py)
and analyse the resulting JSON with [rar_zoom_equal_gbar.py](tools/rar_zoom_equal_gbar.py).
The option also works with [rar_zoom_fdm_bends.py](tools/rar_zoom_fdm_bends.py)
and single [source cutouts](tools/rar_zoom_source.py). Use the same centre,
disc axes and radii on all grids. Include `--wide-fine` for the fourth
CDM grid. The diagnostic reuses the sampled baryon field and requires
an additional forward and inverse scalar FFT per grid. It saves profiles
and contrasts without writing the cubes. Run the snapshot analysis
through Grammar Slurm with memory sized for the largest cutout.

## Fields and reduction order

The uniform periodic cutout has no imposed external field. Let **b** be
the internal Newtonian acceleration of gas, stars and physical sinks.
Compute **u** = (ν − 1)**b** using the same simple ν and acceleration scale
as the [phantom-density source](tools/analyze_qumond_spherical_reference.py).
Interpolate each vector field at the centre and at every midplane sample,
subtract the centre, project inwards and take the azimuthal median.
Adding separately computed medians generally gives a different result.

| Label | Radial acceleration used in the contrast |
| --- | --- |
| B | Median from **b** |
| S | Simple ν applied to the positive scalar B |
| V | Median from **b** + **u** |
| F | Median after removing the centred derivative's null modes from **u** |
| P | Median from **b** plus the longitudinal projection of **u** |
| Q | Median of the actual two-Poisson-solve QUMOND acceleration |
| H | Median of the Newtonian acceleration of the same baryons plus simulated CDM or FDM |

The [projection](tools/rar_zoom_field_split.py) uses the centred gradient
D. Its Fourier wavevector has components sin(kᵢ Δx)/Δx. For every nonzero
wavevector the projection keeps only the parallel component. All eight
modes with each coordinate at zero or Nyquist lie in the null space.
Their real-space projection is the mean within each of the eight index
parity classes. Removing those means before measuring F separates the
checkerboard modes from the transverse field. A uniform acceleration
already cancels upon centre subtraction.

## Signed contributions

Apply the existing balanced outer-minus-inner weights to the logarithm
of each six-ring profile. Denote this operation by C. The paired output
reports the following terms in dex.

| Output | Contribution |
| --- | --- |
| scalar_enhancement | C(S) − C(B) |
| vector_minus_scalar | C(V) − C(S) |
| null_removal | C(F) − C(V) |
| transverse_removal | C(P) − C(F) |
| solver_minus_longitudinal | C(Q) − C(P) |
| baryon_minus_control | C(B) − C(H) |

The sum must equal C(Q) − C(H) on each grid. The ordering specifies
the intermediate profiles because both the median and logarithm are
nonlinear. The halo term concerns the bend of the total force relative
to the baryon force. It does not take a logarithm of a dark-only force.
An intermediate nonpositive median leaves that split undefined. The
original pair and its model comparison retain their original status.

## What the finite-difference term measures

The reference solver applies a centred divergence, the inverse
seven-point Laplacian and a fourth-order gradient to the excess field.
These operators do not compose to the centred orthogonal projection.
For a single longitudinal mode along one grid axis with θ = k Δx,
0 < θ < π, the transfer from excess amplitude to solver response is

\[
T(\theta)=\frac{\sin\theta(8\sin\theta-\sin2\theta)}
                 {24\sin^2(\theta/2)}
         =\cos^2(\theta/2)\left[1+\tfrac23\sin^2(\theta/2)\right].
\]

At four cells per wavelength T = 2/3 even though the transverse component
is zero. This factor applies to the excess of that Fourier mode. It is
not a correction for the circular speed of a galaxy. The
[synthetic tests](../tests/test_zoom_field_split.py) check the transfer,
oblique incidence, null modes, orthogonality and a tilted disc.
The [snapshot fixtures](../tests/test_rar_zoom_source.py) check both
dark components on four grids and reproduce the original balanced gaps.

Compare the signed terms over mesh and box changes before interpreting
a transverse contribution. All depend on the discretized baryonic field,
periodic boundary and sampling. The split cannot certify AMR boundary
accuracy, mass convergence, wave timing or a self-consistent QUMOND
formation history. No observed velocity enters this calculation.
