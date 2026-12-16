# Opposing baryonic accelerations at three radii

Grammar 1764102 at f08254e9 applies the [0.05 dex tolerance](../hgmatch_1762246/README.md) to [the same sky sectors](../angst_sweep_1764031/README.md) with radii defined in each trial disc plane. It uses only the Newtonian baryon fields at M/L 0.5 and 0.7. Their linear interpolation is exact for a fixed gas map, stellar profile and numerical operator. The [test](../../tools/angst_match.py) intersects the two linear ratio inequalities and positivity conditions for all three radii simultaneously. Each case may use a different common M/L between 0.5 and 0.7. An empty interval is a failure.

The primary all-ray check pairs every sampled ray with its opposite at the same radius. The mean check first averages accelerations on each side and can hide local mismatches. Raw forces are in the periodic simulation frame. The central variant subtracts the Newtonian vector interpolated at the photometric centre before taking radial components. The odd bend removes any constant vector, but a ratio of accelerations remains frame dependent.

[Counts](ranges.csv) give the number of feasible settings out of 16 (eight geometries times two meshes). The [details](details.csv) retain interval endpoints and the maximum absolute log ratio at M/L 0.6, left blank for nonpositive accelerations. These settings are correlated and overlapping sectors are not independent. No velocity data enter.

## Selection outcome

At 50 percent common coverage and with the outer light requirement, none of the 12 DDO 99 wedge placements admits a match in any setting. This persists for wedge means and for both frames. In particular, the overlapping 60° and 52.5° apertures with [separated force predictions](../angst_fixed_1764073/README.md) fail. Retain the signal as a morphology diagnostic only.

DDO 190 has raw all-ray matches, including the 30° wedge at 135° and 15° wedge at 142.5° in all 16 settings. Neither survives the central subtraction on all rays. No eligible DDO 190 placement passes the all-ray criterion in the central frame. The 30° wedge at 135° passes the central mean test in 14 settings, illustrating how averaging changes selection.

The comparison here refers to equal deprojected radial coordinates for each orientation. A common set of sky pixels is a different experiment. Do not relax the matching tolerance, pool sectors or choose a frame after inspecting these results. Neither galaxy supports a frame-robust matched-acceleration claim on this design.

Verify with `sha256sum -c artifacts.sha256`.
