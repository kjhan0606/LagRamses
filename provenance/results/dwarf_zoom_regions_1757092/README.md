# Predicted IC cost at the dwarf mass resolution

Grammar 1757092 ran revision 360ee988 using the [four-radius traces](../dwarf_trace_all_1756982/README.md). It retained all twelve DDO 47 high-M/L ranks. Two passed the five-centre and neighbour screen. For each, we propagated the smallest spherical count over the five centres to the first of L12 and L13 with at least one million equivalents. This assumes unchanged mass and full coverage by fine particles. It gives neither a particle count in an evolved zoom nor an inner force resolution.

| Group | Smallest L12 count estimate | Traced L8 cells | L12 noise side | Single array GiB | All noise files GiB | GRAFIC GiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 973 | 2,018,187 | 989 | 760 | 3.27 | 4.12 | 2.92 |
| 1059 | 2,086,853 | 810 | 3192 | 242.31 | 280.89 | 12.09 |

The ellipsoid covers every corner of every traced cell, expanded along each coordinate by four fine cells. The estimate follows the [ellipsoid padding](https://github.com/kjhan0606/lagMUSIC/blob/4b81ae9e4ba550d4fa230b62445b3613bb157147/src/plugins/region_ellipsoid.cc#L709-L768), [grid alignment](https://github.com/kjhan0606/lagMUSIC/blob/4b81ae9e4ba550d4fa230b62445b3613bb157147/src/mesh.hh#L4830-L5013) and [cubic transfer grid](https://github.com/kjhan0606/lagMUSIC/blob/4b81ae9e4ba550d4fa230b62445b3613bb157147/src/main.cc#L119-L163) in this MUSIC build. The doubled cube dominates the noise file size. FFT work arrays and resident solver memory are additional. Float rounding near an alignment boundary can change a forecast. Check each realized hierarchy and mask.

[Checks](products/checks.txt) reproduce both logged Group 1059 shifts and all convolution sizes, including the costly L12 attempt. Full subdivision into octets preserved the expanded outer corners. [Regions](products/regions.json) store the prospective inputs and grid dimensions. The [size table](products/sizing.csv) preserves exclusions. Job 1757105 applies the same procedure to the 512³ sample after 1756990 succeeds, without generating ICs.

Use 973 for the L12 technical test. It remains marginal in the 256³ parent, with [four alternate centres below 500 equivalents](../ddo47_trace_1756700/README.md). The lower IC cost does not improve its scientific rank. Both objects belong only to the V-band M/L 2 scenario. A test of the fiducial population still requires the finer parent, explicit halo recovery, contamination measurements and local force convergence.
