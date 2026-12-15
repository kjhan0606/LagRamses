# How much bend separation survives removal of a shared pressure correction?

Grammar 1753425 used the two overlapping DDO 154 pilot contrasts at 120 to 300 arcsec. The seven ring weights come from [the archived profile](../ddo154_force_grid_1749741/profile.json). The model differences come from [the mesh comparison](../rar_pilot_mesh_1753368/terms.csv). The two heights, four grids and 18 prescribed NFW assignments give 144 cases per covariance. All use the same galaxy.

Let W contain the two bend rows and d = 2 log10(Vcirc/Vrot) for the Iorio rings. We contract W with a unit vector perpendicular to Wd. Thus the projected acceleration in dex is unchanged for any common fraction of d added to log acceleration. The code checks both observed endpoints, propagates the seven-ring covariance through W, and independently verifies the retained distance by removing the whitened pressure direction. This projection discards one coordinate even for a small correction. It does not constrain the amplitude to the physical interval.

| Assumed circular speed errors | Joint distance | Retained distance | Fraction of distance retained |
| --- | ---: | ---: | ---: |
| Independent | 0.349–0.616 | 0.219–0.377 | 60.5–62.9% |
| Exponential correlation over 1 kpc | 0.443–0.782 | 0.332–0.571 | 72.2–75.0% |

Distances measure model separation in units of propagated error. The earlier 2.026 for a single bend used CB1989 errors. Here both columns use Iorio circular errors, including shared rings. Only the comparison within a row isolates projection loss. Neither covariance was inferred from a beam fit. We condition on the reported pressure template and ignore its estimation error.

At 62.5 pc with the nominal SPARC halo, increasing gas height from 0.20 to 0.65 kpc reduces the projected gap from 0.02162 to 0.01539 dex. The observed contrast is 0.01889 dex. Independent fractions between zero and one at each radius can move it by up to ±0.05322 dex because the seven signed terms sum to zero for a common fraction. This is an extreme sensitivity bound without equilibrium constraints. The projected errors are 0.06043 and 0.03987 dex. These two bends alone offer little discrimination in this dataset. A physically constrained radial pressure model and independent galaxies remain necessary.

In summary.json the range columns are joint distance, retained distance and their ratio. The input hashes refer to the original Slurm directory. The job wrote no simulation dumps.
