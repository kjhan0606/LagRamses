# Static refinement coverage in a sampled NFW halo

Grammar 1760433 ran [a static particle experiment](../../tools/g480_cic.py) at 00d043af. The halo uses [case A](../ngc1744_centres_1751479/products/budgets.csv) truncated at R200, populated at the [L12 mass](../ngc1744_parent_1758264/products/mass.csv). Each of twelve realizations draws a new spherical sample, mesh phase and disc orientation. The same realization supplies all levels and both refinement thresholds. Use the six 120–200 arcsec radii and eleven rays per side from the [shot covariance study](../g480_shot_1760415/README.md). No velocities enter.

## Contract and scope

The [Group 480 build](../g480_build_1758964/README.md) uses source 9caad937. In patch/lagRamses/rho_fine.kjhan.f90 eligible dark matter deposits cloud-in-cell number weights for refinement. Each simulated particle has mass 2⁻³⁶ in box units, below the 2⁻³⁵ cut in the [L12 test](../g480_force_1759091/effective.nml). Compare effective counts four and eight. Follow one expansion from patch/lagRamses/flag_utils.kjhan.f90 with successive face-neighbour requirements 1, 2 and 2. The synthetic checks conserve counts, distribute a corner equally, place a centred particle and expand an isolated flag to 27 cells.

Start each candidate parent level with a complete uniform lattice and no inherited flags. Count a direct flag at each target, a flag after expansion and coverage of all parents of the eight child CIC sites. Limit the random sample to a sphere extending six coarsest parent widths beyond the last target. That padding covers three face steps, one CIC deposition width and target-to-parent offsets. The sampled density and count thresholds omit existing children, level coupling, boundary fallback, dynamics, baryons and any forced minimum refinement. This measures the support from a single density pass. It cannot predict the occupied mesh of the evolved zoom.

## [Coverage](g480_cic_1760433/summary.txt)

| Threshold | Child level | Direct | After expansion | Full interpolation | Complete trials |
|---|---:|---:|---:|---:|---:|
| 4 | 16 | 1584 | 1584 | 1584 | 12 |
| 4 | 17 | 1584 | 1584 | 1584 | 12 |
| 4 | 18 | 143 | 894 | 796 | 0 |
| 8 | 16 | 1584 | 1584 | 1584 | 12 |
| 8 | 17 | 1579 | 1584 | 1584 | 12 |
| 8 | 18 | 0 | 8 | 5 | 0 |

At threshold four the six L18 full-stencil counts are 264, 258, 174, 71, 20 and 9 out of 264 per ring. A comparison using only naturally refined L18 radii can preferentially retain the inner disc. Keep the same angular mask across levels. The 1584 samples share the density field within each realization. These counts carry no independent-binomial uncertainty interpretation.

## Sufficient idealized z = 0 region

[Grammar 1760442](g480_floor_1760442/geometry.csv) at 020b8cae evaluates a local geometric requirement. Let h be the child width, d the assumed offset from the mesh centre and b the number of extra child layers per axis. Each interpolation site differs from the target by at most h per coordinate. Its parent centre lies another h/2 away per coordinate. A spherical parent-centre selection with radius strictly greater than R_outer + d + sqrt(3)(1.5 + b)h therefore covers all these sites. The [script](../../tools/g480_floor.py) rounds up to tenths of a kpc, tests 16 lattice phases per setting and checks its integer count against explicit enumeration in smaller spheres. The five [parent centres](../ngc1744_parent_1758264/products/counts.csv) supply a displacement sensitivity case. The maximum offset is not a bound on the drift of an evolving halo.

The counts below include only the top layer of octs, one per selected parent. Excluded costs include coarser levels, added buffers, ghosts, duplicate allocations and the mesh outside the sphere. Some octs would already be present from natural refinement.

| Child level | Offset (kpc) | Extra layers | Sufficient radius (kpc) | Top octs over 16 phases |
|---|---:|---:|---:|---:|
| 17 | 0 | 2 | 10.8 | 29,027–29,076 |
| 17 | 5.208 | 2 | 16.0 | 94,405–94,501 |
| 18 | 0 | 2 | 9.9 | 178,941–179,075 |
| 18 | 5.208 | 2 | 15.1 | 635,175–635,356 |

Two extra layers are a sensitivity choice. The geometric bound ensures inclusion only given complete parent support. It gives no guarantee on potential boundary error or force accuracy. Use a common physical extent when comparing levels. Measure actual coverage, forces, contamination and centre drift in the zoom.

At 9caad937, patch/lagRamses/flag_utils.kjhan.f90 uses r_refine as a diameter and also restricts ordinary refinement outside it. The opt-in void_refine floor takes effect before the cooling holdback. The parser in read_params.jaehyun.f90 requires geometry at every level below the floor starting at levelmin. A fixed sphere of this size can miss both coarse parent centres and a moving target. Do not insert these local diameters into every level of a production namelist. The present test makes no runtime changes.

Check each retained subdirectory with sha256sum -c artifacts.sha256. The input paths are relative to each isolated job directory.
