# Robustness of THINGS acceleration matching

Grammar 1764168 at 5307126e checks equal source ledgers and intersects the M/L intervals from the [4 arcsec](../things_grav_1764164/README.md) and [2 arcsec](../things_grav_1764165/README.md) calculations. No observed velocities were opened.

The [per-wedge table](ranges.csv) counts settings with a shared admissible M/L on both grids among 16 geometry and softening choices. Interval endpoints are present only for a single M/L shared by every choice. The [summary](summary.csv) reports the number of wedge placements with any or all settings feasible in the simulation frame, after central subtraction and in both frames together. The last test is an additional robustness check. The 0.05 dex tolerance is unchanged. The 50 and 75 percent cuts apply to common stellar and gas coverage. The two angular partitions and phases sample overlapping regions.

| Galaxy | Wedge centre east of north | Opposite | Minimum coverage | Minimum circular projection | Common M/L |
|---|---:|---:|---:|---:|---:|
| NGC 3351 | 15° | 195° | 0.7838 | 0.621 | 0.5–0.7 |
| NGC 3351 | 22.5° | 202.5° | 0.6757 | 0.606 | 0.5–0.7 |
| NGC 4826 | 142.5° | 322.5° | 0.7458 | 0.584 | 0.5–0.7 |

Only these three placements, all 15° wide, survive every setting in both frames at 50 percent coverage. Only NGC 3351 at PA 15° survives the 75 percent cut. Its two sectors at different phases overlap. Retain the exact NGC 4826 coverage below 75 percent. A common acceleration does not imply a detectable model difference. The [isolated softened calculation](../../tools/things_grav.py) is an imaging screen. Before unsealing velocities, check three-dimensional forces, molecular gas, bulge and projection uncertainties and a realistic halo response. Keep the remaining candidates in the denominator.

Verify with `sha256sum -c artifacts.sha256`.
