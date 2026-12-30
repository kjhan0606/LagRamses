# Native QUMOND restart on 16 and 64 ranks at redshift 48.982

The [16-rank run](../g451_q4_16_1897269/) and [64-rank run](../g451_q4_64_1897270/) both read the original 16-rank checkpoint at step 621. They used one [executable](../g451_qdirect_build_1897171/) and identical effective namelists. Job 1897349 checked the file digests, compared the physical runtime switches, verified the four proper-time updates and matched the final grid. Both trials reached step 625 at redshift 48.715623.

## Spatial agreement

After matching octs by level and integer coordinates, [the comparison](cells.json) found 6,920,162 octs at different file offsets. All refinement flags agreed. The leaf volumes summed to one periodic box, and both runs selected the same cells where the zoom tracer fraction exceeded one half. We divide the volume-weighted L₂ norm of the vector difference by the same norm of the 16-rank field. The maximum fractional difference uses the local 16-rank vector magnitude.

| Field | Region | Leaf cells | Relative L₂ | Maximum fractional difference |
| --- | --- | ---: | ---: | ---: |
| Gas velocity | Box | 48,554,269 | 1.45 × 10⁻¹⁶ | 6.78 × 10⁻¹⁵ |
| Gas velocity | Tagged gas | 30,887,649 | 1.10 × 10⁻¹⁵ | 5.28 × 10⁻¹⁵ |
| Acceleration | Box | 48,554,269 | 1.26 × 10⁻¹⁴ | 1.20 × 10⁻¹² |
| Acceleration | Tagged gas | 30,887,649 | 1.84 × 10⁻¹³ | 1.04 × 10⁻¹² |

A [permutation control](../g451_q4_check_1897338/) had tested the coordinate matching on a single physical state. Here the four evolved updates give a maximum scaled difference of 1.29 × 10⁻¹² across the 19 gas fields, the potential and three acceleration components. This statistic divides the peak absolute difference by the largest absolute reference value in the same field and level, with a floor of 10⁻³⁰.

The [ordinary sum of net momentum](history.json) still failed the relative tolerance on near-cancelling components. Immediately before stellar returns the largest relative difference was 5.16 × 10⁻⁶, with absolute differences at most 2.42 × 10⁻¹⁸ in code units. Independent high-precision sums over the same leaves brought these figures to 7.02 × 10⁻¹² and 2.70 × 10⁻²⁴. The independent comparison passed for all four updates.

The [final inventory](../g451_q4_16_1897269/summary.json) found no stars or black holes. The peak hydrogen number density in the tagged cells was 0.02360 cm⁻³. The measurements support this change in rank count during the early gas phase. They cannot test galaxy rotation, a QUMOND restart with a black hole, or the absolute accuracy of the field equation near AMR boundaries.

## Reproduction and storage

The [16-rank](history16.json) and [64-rank](history64.json) histories supply the [cost estimate](../g451_q4_forecast_1897603/README.md). Verify the compact files with `sha256sum --strict -c grammar.sha256`. After the paired checks and the cost calculation finished, we verified the hashes and removed exactly the two temporary step-625 outputs listed in [cleanup.json](cleanup.json), totalling 21,733,596,142 bytes. The original step-621 snapshot, separate production files, inputs, logs and raw digests remain available.
