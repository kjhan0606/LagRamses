# Local patterns in the Group 480 initial force difference

Grammar 1760612 at 7d2b0beb used the paired [initial accelerations](../g480_force_1759091/README.md) at z = 49. The [analysis](../../tools/g480_octets.py) groups eight equal-mass L10 blocks inside each L9 cell. On the undeformed lattice, project onto the seven nonconstant orthogonal sign patterns x, y, z, xy, xz, yz and xyz. Split the linear coefficient matrix into isotropic, symmetric trace-free and antisymmetric parts. The tests isolate each pattern and check the sum of squared norms against the previous L10 minus L9 decomposition for all three samples and fields.

[Fractions of squared L12 minus L11 force difference within the band](octets.csv)

| Parent selection | Octets | Isotropic | Shear | Antisymmetric | Two-axis products | Three-axis product |
|---|---:|---:|---:|---:|---:|---:|
| Virial intersection | 9360 | 22.47% | 49.09% | 2.00% | 22.84% | 3.61% |
| Inner union | 384 | 23.82% | 50.61% | 1.96% | 20.52% | 3.09% |

The relative band RMS reproduces 12.31% and 12.98%. Shear contributes the most absolute difference. Its own RMS change is 11.02% and 13.71%. Mixed products together account for only 4.59% and 3.70% of L11 power but 26.44% and 23.60% of the difference. Antisymmetric modes have a small denominator and account for about 2% of the difference. These are finite lattice patterns in mass coordinates. They cannot diagnose physical vorticity or uniquely identify a solver error.

Separate variations of initial perturbations and force resolution would be needed to identify the cause. Track shear at matched expansion factors before interpreting an evolved halo quadrupole. The parent selections overlap. No disc kinematics enter this comparison.

Verify the retained files with `sha256sum -c artifacts.sha256`. The parent manifest refers to the original run paths and the relative labels path inside the Grammar job directory.
