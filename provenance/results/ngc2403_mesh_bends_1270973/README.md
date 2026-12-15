# NGC 2403 pilot contrast at three uniform cell widths

Use the six radii and observation.weights from the
[frozen pair](../ngc2403_bend_data_1749496/bends.json).
The [coarse](coarse.csv) and [fine](fine.csv) excerpts contain the
original CSV columns and six selected rows in order with LF endings.
The [compiled comparison](resolution_summary.json) uses the THINGS
branch at 128 and 256 cells per side. The [CPU reference](summary.json)
uses SciPy at 256 and 512 cells per side. Both use the same 64 kpc
periodic box and [source](source_contract.json) with stellar M/L 0.5.
The source contract, stellar profile and gas profile hashes in the
THINGS record match the verified manifest of Grammar 1270973.
At all six rings the common 256 QUMOND values agree within 2e-14
in relative terms. Keep the finite resolution steps separate.

Let d denote delta_log10_gqumond_dex in coarse.csv or
delta_log10_gq_512_over_256_dex in fine.csv. Each is finer minus
coarser. The balanced row sums to zero within each triple. As in the
[AMR comparison](../ngc2403_boundary_bends_449879/README.md), subtract
the central d from the two endpoint values before applying the weights.
The intervals below round the four products outwards in millionths
of a dex. They describe arithmetic precision only.

| Weighted difference | 0.50 to 0.25 kpc | 0.25 to 0.125 kpc |
| --- | ---: | ---: |
| W1 (d1 − d2) | −885 to −883 | −223 to −222 |
| W3 (d3 − d2) | 2129 to 2131 | 149 to 150 |
| W4 (d4 − d5) | −373 to −371 | 264 to 265 |
| W6 (d6 − d5) | 8983 to 8986 | 2445 to 2447 |
| Total | 9854 to 9863 | 2635 to 2640 |

The total shift remains positive but the inner triple changes sign.
The outer endpoint at 2.78 kpc relative to 2.37 kpc supplies more
than 90 percent of each net change. A smaller total shift does not
establish a common convergence order for both features. The source
is resampled on each grid, so the changes include density sampling,
force discretization and interpolation. The separate AMR experiment
uses a different median convention. The main photometric halo
comparison uses FR02 gas in a 256 kpc box. Neither the signed shift
nor a convergence correction transfers directly to those comparisons.
The fine step alone is about 12 percent of the pilot's 0.02146 dex
linear error scale for independent measured velocities.
