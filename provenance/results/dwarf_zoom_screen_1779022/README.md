# Combined dwarf zoom screen

Grammar 1779022 replayed the archived 256³ catalogue, five-centre profiles, region sizing and shell counts at revision 8a0c9650. The pair table in this replay is synthetic. No cross-resolution status is inferred from it. The 512³ screen (1779023) requires successful pairing (1774174), region sizing (1774175) and aperture counts (1774176). It will use the [existing selection rules](../dwarf_selection_design/README.md) and the [cross-resolution checks](../dwarf_selection_design/cross_resolution.md).

One row represents one group even when several photometric mass estimates select it. The ranks column preserves each original mass rank. The parent shell counts describe sampling and do not enter the ordering. Neither observed rotation velocities nor agreement with a force model enter the calculation.

Only DDO 47 at stellar M/L 2 has ranked objects in this replay. Of 12 groups, 973 (rank 3) and 1059 (rank 12) have region forecasts. Only 1059 clears the 500-particle equivalent threshold for all five centre choices. Its forecast cache alone requires 280.89 GiB, compared with 4.12 GiB for 973. Every group has at least one empty shell for each centre. Neither group is a production selection.

The minimum count extrapolates the smallest parent mass inside R200c across all five centres to the proposed particle mass. It assumes the same enclosed mass at higher resolution. It does not measure the final high-resolution membership in a hydrodynamic zoom. Verify the realized count, contamination and local force convergence separately. A target below the resolution limit of the coarse box remains eligible for the fine-parent screen. Keep stable cross-resolution matches separate from untestable cases.
