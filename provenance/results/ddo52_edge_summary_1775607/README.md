# DDO 52 | Can moving a refinement face reverse the model contrast?

Grammar 1775607 reconstructed the QUMOND contrast from the three
equivalent speeds and checked the differences in all 720 rows of
[the force test](../ddo52_edge_1775604/). The table excludes the
6 kpc reference from the extrema and uses interpolation at leaf centres.
Each row combines two H I maps, two edge locations, two axes and nine
halo choices. These repeated cases describe a single galaxy.

| Finest cell | Halo | QUMOND minus halo (dex) | Largest shift (dex) | Largest fractional shift |
|---|---|---:|---:|---:|
| 250 pc | NFW | −0.05373 to −0.02978 | 0.01267 | 29.0% |
| 250 pc | DC14 | −0.08429 to −0.03208 | 0.01226 | 25.7% |
| 125 pc | NFW | −0.05659 to −0.04270 | 0.00446 | 8.4% |
| 125 pc | DC14 | −0.08678 to −0.04378 | 0.00426 | 7.3% |

Maxima refer to separate comparisons. At 125 pc, even the minimum
halo contrast minus the maximum QUMOND contrast across different
maps and edges is positive (0.04145 dex for NFW and 0.04204 for DC14).
Both sampling rules preserve the sign. Changing the sampling rule
can move the NFW difference by 0.00151 dex at the 3.5 kpc edge.
Changing the finest spacing from 250 to 125 pc moves it by up to
0.01357 dex there, compared with 0.00473 dex at the 5 kpc edge.
Two spacings cannot bound the continuum error.

The largest absolute change in QUMOND ring speed is 0.419% at 125 pc.
At 72 arcsec on the robust map with the x boundary at 3.5 kpc, the
peak directional acceleration change reaches 10.42% of the original
ring median while the representative speed changes by 0.332%.
This experiment changes the resolved density as well as the force
operator and sampling. It does not isolate an error in a Poisson stencil.
Keep the compared rings inside a common refined volume for local tests
and verify the directional forces separately. Sign stability of these
predictions does not establish observational discrimination.
