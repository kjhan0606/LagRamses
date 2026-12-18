# Timestep refinement reduces but does not eliminate negative gas energy

Grammar 1779724 used the original gravity work scheme with a fractional
expansion cap of 0.00625. The 256³ parent reached a = 0.020007157295234
after 111 updates. This older runner verifies the endpoint and allows
intermediate negative internal energies. Its COMPLETE marker does not
admit the thermal history for physics comparisons.

| Cap | Updates | Negative cell updates | Fraction | Final specific thermal energy (km²/s²) |
|---|---:|---:|---:|---:|
| 0.1 | 7 | 13,710,189 | 11.6742% | 2.98369 |
| 0.025 | 28 | 1,705,063 | 0.3630% | 2.55196 |
| 0.00625 | 111 | 156,613 | 0.00841% | 2.52999 |

[Rank reports](../peak_eint_counts_1779744/) establish at least 73
affected updates on the finest time sampling. These counts include
repeat visits to a cell. The [global floor bound](../peak_floor_bound_1779733/)
was never exceeded on that trajectory. A small global excess cannot
exclude a local failure. The [energy ledger](../peak_lcdm_heat_1779729/)
also shows that the absolute difference between the summed applied
and reported cooling changes falls from 0.009092 to 0.000114 km²/s²
between 28 and 111 steps. Direct pre-cooling checks remain necessary.

The HDF5 snapshot and rank logs stay in
/gpfs/kjhan/RAR_QUMOND/runs/peak_parent_lepoch_1779724.
Verify local metadata with sha256sum --ignore-missing -c artifacts.sha256.
