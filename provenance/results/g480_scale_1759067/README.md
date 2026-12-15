# Velocity and gravity across the Group 480 initial trace

Grammar 1759067 at f2d4277c used the [verified L11 acceleration sample](../g480_force_1759063/README.md) at z = 49. The first region below is the intersection of five parent R200c selections. The second is the union of the 9.38 kpc spheres. Both selections use the parent at z = 0. They refer to initial mass patches here.

| Quantity | Alignment, 1,170 common parents | Fitted RMS fraction | Alignment, 48 inner parents | Fitted RMS fraction |
|---|---:|---:|---:|---:|
| L8 vectors | 0.999698 | 0.02457 | 0.999419 | 0.03408 |
| L9 vectors | 0.999661 | 0.02604 | 0.999311 | 0.03713 |
| L10 vectors | 0.999622 | 0.02750 | 0.999185 | 0.04038 |
| Trace-free gradients | 0.996271 | 0.08628 | 0.995431 | 0.09549 |

The [analysis](../../tools/g480_scale.py) uses the [parent membership labels](../g480_members_1758840/README.md). L8, L9 and L10 denote averages over successively smaller initial mass patches in the same realization. For vectors, remove one mean vector from each region and field, then compute the normalized inner product over all remaining components. The gradient fit uses the 4 × 4 × 4 L10 block centres within each parent. It retains only the symmetric trace-free part of the gradient with respect to the initial lattice. This quantity probes anisotropy before collapse. It is not a final halo quadrupole.

The velocity and force have different units. For cross-field rows, interpret the dimensionless alignment. The gain gives the least-squares conversion in code units. The fitted fractional RMS divides the residual norm by the norm of the target field. The fit removes one multiplicative factor shared across all components in the selection. Cross-field differences without unit conversion are left blank. Grammar 1758931 also verified the sign, gain and gradient extraction with a uniform shift, isotropic expansion, rotation and a known trace-free component.

The larger gradient residual motivates comparing both fields across L11 and L12 at fixed smoothing. These are differences between initial velocity and gravity after rescaling, with no attribution to numerical error. They provide no test of a gravity model against galaxy data.

[Vector results](vectors.csv) · [Gradient results](shear.csv)
