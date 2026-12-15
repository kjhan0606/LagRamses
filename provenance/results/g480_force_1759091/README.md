# Paired initial gravity for the Group 480 zoom

Grammar 1759091 read the L12 one-fluid initial conditions at z = 49 in 19 min 31 s including the first step and verification. The check matched the [unmodified reader](../g480_read12_1758889/README.md) and registered pre-kick velocities against the initial fields. All 12,001,280 tagged sites entered the initial synchronized gravity sample exactly once. The [regional counts](regions.csv) show no coarser evaluations or fallback stencils in this sample. The [effective configuration](effective.nml) requested no snapshots during the test.

Compare with the [L11 fields](../g480_force_1759063/README.md) on equal initial mass blocks at L10. Each block contains eight L11 or 64 L12 samples. Remove the regional mean vector. Divide the norm of the difference by the L11 norm without fitting a scale. The shear uses a symmetric trace-free linear gradient on the undeformed lattice within each L8 parent. The virial intersection and inner union use the [parent selections](../g480_members_1758840/README.md).

| Region | L8 vector difference | L9 | L10 | L10 shear difference | L10 torque angle |
|---|---:|---:|---:|---:|---:|
| Virial intersection | 0.202% | 0.487% | 0.815% | 3.675% | 0.070° |
| Inner union | 0.377% | 0.912% | 1.570% | 4.389% | 0.108° |

[Vectors](g480_scale_1759092/vectors.csv) and [shear](g480_scale_1759092/shear.csv) come from 1759092. Removing the best gain still leaves 0.815% and 1.569% of the L11 vector norm at L10. The [torque comparison](g480_torque_1759489/changes.csv) from 1759489 admits zero absolute change under the unresolved moment bounds. These angles describe the compressed lattice.

[Grammar 1760328](g480_bands_1760328/bands.csv) separates the L10 block field into three orthogonal components. The L10 minus L9 component accounts for 64.46% and 66.53% of the squared difference. Within that component, the relative RMS differences reach 12.31% and 12.98%, while the L12 to L11 amplitude ratios are only 1.0194 and 1.0212. This component has a smaller denominator than the full L10 field. The difference includes changes to the sampled initial perturbations as well as the force discretization.

These are initial acceleration differences. The [parent radial moments](../g480_radial_1760354/README.md) require an evolved zoom for a resolution comparison. The 12-step series 1759575 and its dependent analyses target early evolution only.

The raw force arrays and binary remain in /gpfs/kjhan/RAR_QUMOND/runs/g480_force_l12_1759091. Verify the retained files with sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256 in this directory and sha256sum -c artifacts.sha256 in each analysis subdirectory.
