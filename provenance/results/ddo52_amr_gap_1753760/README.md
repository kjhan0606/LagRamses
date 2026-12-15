# DDO 52 at the native mass-map pixel spacing

Grammar 1753759 took 13 min 43 s and peaked at 20,577,656 KiB. The [adaptive fields](../ddo52_amr_extent_1753759/extent.json) use the [verified iterative solver](../ddo52_amr_extent_1753754/README.md) at a finest spacing of 0.125 kpc. The eight maximum relative residuals for the two Poisson solves are below 2e-12. This measures algebraic accuracy. The calculation reconstructs a static operator in Python. It does not establish the accuracy of the compiled adaptive solver in a time-dependent simulation.

Grammar 1753760 reproduced the [two-spacing pairs](../ddo52_amr_gap_1753713/gaps.csv) byte for byte. See [three-spacing pairs](native.csv) and [group statistics](analysis.log). Every paired QUMOND bend is lower than the halo bend at all three spacings. At the finest spacing the signed differences over both maps, four regions and nine assignments per family are as follows.

| Halo | Range (dex) | Largest change from 0.25 kpc | Largest mesh effect | Largest source effect |
|---|---:|---:|---:|---:|
| NFW | −0.05660 to −0.04790 | 0.006663 | 0.000923 | 0.000217 |
| DC14 | −0.08689 to −0.04846 | 0.006268 | 0.000926 | 0.000219 |

Mesh compares adaptive and uniform fields at identical density. Source compares that uniform result with the direct uniform representation of the map. A change in cell width also changes the sampled mass and force distribution within the disc. Its maximum effect is larger than either fixed-spacing difference.

In 108 of 144 pairs the last absolute change was smaller than the previous one. All 72 pairs at 1 kpc vertical half-width satisfied this diagnostic, compared with 36 of 72 at 2 kpc. No uniform convergence order or continuum error bound follows. These are sensitivity settings of one galaxy, with prescribed haloes. They supply no independent observational detections or hydrodynamic halo predictions.
