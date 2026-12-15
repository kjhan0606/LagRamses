# Initial angular momentum and spatial shape of Group 480

Grammar 1760879 at 9744c8ce used the displaced z = 49 [L11](../g480_ic_1758457/README.md) and [L12](../g480_l12_1758504/README.md) particle sites. Each initial parent has equal total mass. Use the [five-centre intersection and inner union](../g480_members_1758840/README.md) independently. The regions overlap. These are fixed labels from the parent halo. Final zoom membership remains unknown.

The [calculation](../../tools/g480_shape.py) adds GRAFIC position displacements divided by the nominal 25 Mpc/h box length with single precision rounding to unwrapped lattice coordinates. Use the GRAFIC velocity components in their common input units. A fitted positive factor must reproduce the corresponding pre-kick RAMSES L10 block averages to relative RMS below 10⁻⁶. This checks registration and leaves absolute normalization untested.

Form the equal-mass mean of the cross product of centred position and velocity and the trace-free second moment of centred position. Compute both from all sites, then repeat with L10 block means. Each block represents eight L11 or 64 L12 particles. Verify the exact split into the moment of block means plus the mean moment within blocks. Check a synthetic solid rotation and translation invariance.

[Results](shape.csv) give the L12 minus L11 change divided by the L11 full moment norm. The compressed column keeps the same denominator. The bias-to-gap ratio divides the norm of the change caused by averaging by the full resolution difference norm. Loss at each level uses the full norm at that level. The shape statistic is a spatial tensor, distinct from the radial gravitational quadrupole.

| Region | Moment | Full relative change | Compressed relative change | Averaging bias / full gap |
|---|---|---:|---:|---:|
| Virial intersection | Angular momentum | 0.13900% | 0.13899% | 0.0223% |
| Inner union | Angular momentum | 0.04913% | 0.04924% | 0.2434% |
| Virial intersection | Shape | 0.003254% | 0.003345% | 29.03% |
| Inner union | Shape | 0.008313% | 0.004552% | 60.15% |

The angular momentum directions differ by 0.06424° and 0.02495° using all particles. Block means yield 0.06422° and 0.02501°. Averaging has little impact on this initial direction comparison. The small shape difference is far more sensitive, particularly for the inner patch. The 60.15% refers to the difference tensor, not the shape amplitude. Retain the within-block second moments or individual positions when comparing evolved shapes. Initial alignment alone gives no evidence of late-time disc alignment.

Verify retained files with `sha256sum -c artifacts.sha256`. Parent hashes refer to the original data on GPFS.
