# Gas thickness differences in NFW, QUMOND and FDM

Grammar arrays 1766944 and 1766945 completed all six tasks with exit 0. The former enlarges the box at fixed spacing. The latter retains the 20 kpc box and increases the full mesh to 384 cubed. The input physics matches the [256 cubed reference](../ddo154_hydrostatic_1766934/README.md).

| Radius (kpc) | NFW mean absolute height (kpc) | QUMOND mean absolute height (kpc) | FDM mean absolute height (kpc) |
| ---: | ---: | ---: | ---: |
| 0.294 | 0.172 | 0.113–0.114 | 0.191–0.192 |
| 2.350 | 0.379–0.381 | 0.153–0.155 | 0.378–0.380 |
| 5.876 | 0.822–0.824 | 0.351–0.364 | 0.824–0.827 |
| 7.639 | 1.078–1.080 | 0.560–0.600 | 1.082–1.084 |

The ranges are approximate and span all three numerical settings. At 2.350 kpc the NFW-to-QUMOND height ratio ranges from 2.455 to 2.482 and the FDM-to-QUMOND ratio from 2.446 to 2.475. The maximum relative change in the QUMOND height across the native rings is 6.31 per cent for the enlarged box and 1.55 per cent for the refined mesh, while the NFW and FDM changes remain below 0.71 per cent. These are discrete numerical comparisons, not continuum error bounds; the box sensitivity of the absolute QUMOND rotation speeds reaches 2.52 km/s at the sampled rings.

The gas within the final native radius accounts for at most 0.0065 per cent of the total gas mass with negative squared circular speed. The total fraction over the tapered disk remains 0.41–0.52 per cent. A model of the outer pressure boundary is required before the candidate states can serve as live hydrodynamic initial conditions. We have not assumed that negative squared rotation can be replaced by zero without a dynamical effect.

The source treats the observed dispersion as an isotropic effective pressure and holds the stellar distribution and dark envelope fixed. The gas and the FDM wave contribute self-gravity. No production galaxy simulation, cooling, star formation or AGN evolution enters this experiment. The large thickness difference between the tested force models is a model-specific prediction. Interpret it through the [observational projection](../ddo154_hydrostatic_projection_1766960/) with geometry and tracer uncertainties.
