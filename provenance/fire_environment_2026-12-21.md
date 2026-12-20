# Environmental sensitivity of the m11b radial acceleration relation

We tested the three outer pairs from the [m11b exploration](fire_matched_acceleration_2026-12-21.md).
The quantity D = log₁₀[g(b)/g(a)] uses the mean inward acceleration
in the plane of the neutral gas, with a < b. All pairs meet the intrinsic
Newtonian baryon criterion |Dbar| ≤ 0.03 dex across three meshes.
A uniform acceleration cancels from the Newtonian relative motion.
In QUMOND it enters the nonlinear source before the second Poisson solve.
This calculation measures the sensitivity of a fixed galaxy. We did
not add an external potential to its rotation speed or evolve the gas.

## How large is the contribution of the surrounding gas and stars?

[Grammar 1797320](results/rar_p2_fireshellfield_1797320/field.csv)
used the [same particles](results/rar_fire_shell_1797148/) at radii
20–114 kpc as the [aperture study](fire_outer_geometry_2026-12-21.md).
Their direct Newtonian field at the origin has magnitude 3.75 × 10⁻⁵ a₀.
The sum of the individual magnitudes is 5.30 × 10⁻⁴ a₀. This is an
upper bound at the centre for those particles at their actual distances
without periodic images. The periodic field at the centre is 3.68 × 10⁻⁵ a₀.
At 10.25 kpc the rms vector difference from the central value reaches
4.12 × 10⁻⁵ a₀. A spatially uniform field therefore omits a substantial
part of this shell's contribution.

On a 512³ grid in a 256 kpc periodic cube we compared the field of
the inner 20 kpc with two alternatives. One adds the uniform Newtonian
vector at the centre due to the exterior particles. The other includes
the exterior particles in the density. Each alternative recomputes
QUMOND from its own source. Both endpoints of the aperture test match
the earlier solve to 10⁻⁸ relative tolerance. Entries give D in dex.

| Radii (kpc) | Inner alone | With uniform field | With exterior particles |
|---|---:|---:|---:|
| 7.75, 9.75 | 0.024144 | 0.024118 | 0.023664 |
| 7.75, 10.25 | 0.033163 | 0.033132 | 0.032618 |
| 8.25, 10.25 | 0.032070 | 0.032046 | 0.031710 |

All three contrasts remain positive. The largest change from including
the outer particles is 0.000545 dex. The differences are specific to
this discretization. Their signs do not constrain the field beyond
114 kpc, where neighbours and large-scale structure may contribute.

## Conditional uniform-field experiment

We fixed the 20 kpc source, a₀ = 1.2 × 10⁻¹⁰ m s⁻², and the 250 pc
Gaussian mass filter. We added a constant Newtonian acceleration to
the Newtonian vector before evaluating the simple interpolation function.
Only the divergence of the excess flux enters the second Poisson
equation. The periodic derivative removes a uniform flux. We subtract
the mean acceleration weighted by the source particle masses before
computing angular moments. This subtraction cancels exactly in an
ideal full-ring radial mean. We sample both signs of the disc normal
and of two orthogonal in-plane axes. The first in-plane axis is the
normalized cross product of the normal and the Cartesian basis vector
least aligned with it. The other completes the right-handed basis.

[Grammar 1797313](results/rar_p2_fireenv_1797313/) used a 512³ mesh
in a 64 kpc cube. Array elements [1797315](results/rar_p2_fireenv_1797315/)
and [1797316](results/rar_p2_fireenv_1797316/) used 256³ in 64 kpc
and 384³ in 96 kpc. An independent full-volume solver on a random
32³ source matched the slab method to 1.6 × 10⁻¹⁵ relative force error
for a non-axial external field. Zero-field forces reproduce the prior
256-angle result. The first array 1797304 stopped on a shape mismatch
in the angular regression. Revision 50017064 uses the corresponding
subsample of the direction vectors. The failed run supplied no result.

[Grammar 1797335](results/rar_p2_fireenvplot_1797335/sensitivity.csv)
counts an increase only when all three meshes give positive D for
the same vector. All 54 combinations of pair and nonzero vector agree
in sign across the grids. These are repeated perturbations of one galaxy.

| Radii (kpc) | Total Newtonian D | Isolated QUMOND D | Increasing at 0.003 a₀ | At 0.03 a₀ | At 0.1 a₀ |
|---|---:|---:|---:|---:|---:|
| 7.75, 9.75 | −0.08320 | +0.02262 | 6/6 | 0/6 | 0/6 |
| 7.75, 10.25 | −0.10176 | +0.03163 | 6/6 | 0/6 | 0/6 |
| 8.25, 10.25 | −0.08016 | +0.03106 | 6/6 | 4/6 | 4/6 |

The two D columns use the 512³, 64 kpc calculation. The Newtonian
total includes the simulated dark halo and uses 256 azimuths. QUMOND
uses only baryons and 512 azimuths. With the two larger fields the last
pair decreases for both signs of the second in-plane axis. That pair
has Dbar = −0.0000985 dex on the fine mesh. At 0.03 a₀, D ranges from
−0.00598 to +0.00820 dex across directions and grids. Even where the
sign matches that of the halo, its magnitude differs substantially.

![Conditional response to six directions of a Newtonian external field](results/rar_p2_fireenvplot_1797335/environment.png)

[PDF](results/rar_p2_fireenvplot_1797335/environment.pdf).
The horizontal positions are categorical. Diamonds show the isolated
reference. The offsets at fixed strength separate directions, with
the fine grid shown by symbols. The bars describe numerical variation.
They do not estimate observational uncertainty or sample variance.

Across all pairs and fields the maximum absolute change in D is
0.0000063 dex or less on doubling angular sampling, 0.00042 dex
on halving cell width, and 0.00229 dex on changing the box size at fixed
cell width. The largest change in radial force is 2.12 per cent.
These comparisons test mesh dependence in a periodic calculation.
They do not guarantee the sign at infinite volume.

The rms tangential force reaches 11 per cent of the mean radial force
for some directions. A model of non-circular gas motion is necessary
to turn these shifts into a spectroscopic prediction. The six chosen
directions have no probability weights and the trial fields were not
inferred from neighbours. A test in another galaxy should constrain
the Newtonian environment independently of its velocities. The three
pairs here share four radii in a single ΛCDM snapshot. No comparison
between galaxies evolved in the two gravity models follows from this
static test.
