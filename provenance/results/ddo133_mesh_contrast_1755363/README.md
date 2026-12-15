# DDO 133 contrast under gravity refinement

Grammar 1755363, 61facb7. We used the [fixed-source refinement](../ddo133_gravity_check_1754150/README.md) for P3, PA 20 degrees, extended light at M/L 0.3 and robust H I. Each 62.5 pc map pixel becomes four equal-mass pixels at 31.25 pc. This changes the discretization of the same surface map. No observed velocities, extra angular information or AMR boundaries enter.

The [free-tide objective](../ddo133_free_contrast_1755298/README.md) minimizes peak fractional annular density contrast. The 10% brackets at 125 and 62.5 pc reproduce [the map audit](../ddo133_map_contrast_1755337/README.md) to 1e-10. At 31.25 pc the required contrast lies between 0.51757 and 0.51791. This rises by 0.00445–0.00506 from 62.5 pc, much less than the change from 125 pc. Only one source configuration has all three grids.

| Tolerance at 62.5 pc | Frozen halo error at 31.25 pc | Updated spherical density, same contrast profile |
|---|---:|---:|
| 10% | 10.43% | 10.39% |
| 5% | 5.33% | 5.34% |
| 1% | 1.53% | 1.48% |

The denominator is the destination norm of the QUMOND minus Newtonian baryon m=2 force. Its vector change falls from 3.66% to 1.07% between successive refinements. Keeping the entire fitted halo fixed changes the mean circular speed relative to the destination QUMOND curve by at most 0.0475 km/s on the finer transition. Recomputing the mean density holds all dimensionless complex coefficients fixed, including the core and tail. A 1% match on one grid is sensitive to discretization even though the mean speed is stable.

[Refits](products/fits.csv) · [All directed transfers](products/transfer.csv) · [Complex coefficients](products/coeff.npz)
