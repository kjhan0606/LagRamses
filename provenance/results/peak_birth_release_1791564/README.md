# Can dense gas in the target region reach the birth level early?

Grammar 1791564 used the QUMOND build from 1791551 at d7a1072f
and the driver at f5c9d904. Both runs start with the same L3 to L5
GRAFIC data at z = 49. Both keep the cosmological cooling restriction
and nlevel_collapse = 0. The [early run](early.nml) turns on
rar_early_gas_refine. This line is the only change from the
[control](held.nml). Each run takes 160 equal steps of 0.0025.
Stars and black holes require L7 and a target fraction above one half.
The source cube spans two L7 cells.

| Quantity | Control | Early refinement |
|---|---:|---:|
| Finest occupied level | 6 | 7 |
| Total final leaves | 1205 | 4096 |
| L6 leaves outside the target | 0 of 64 | 1068 of 1520 |
| L7 leaves outside the target | No L7 cells | 0 of 512 |
| New star particles | 0 | 69 |
| Stellar mass at the end in box units | 0 | 0.0002095607 |
| Black holes | 0 | 0 |
| Largest absolute mass discrepancy in box units | 0 | 2.0 × 10⁻¹⁵ |
| Maximum residual of the two field solves | 7.82 × 10⁻¹⁰ | 9.95 × 10⁻¹⁰ |

All previously reported numerical diagnostics in [1791360](../peak_birth_release_1791360/)
agree for the respective controls and early runs. That earlier comparison
released L6 parents globally. Only the early snapshot size changed among
the common summary entries. We verified the extra level and fraction
attributes in its HDF5 header. The control has neither attribute.

The target cut limits the extra refinement request. The mesh also
supports neighbouring cells and moving sources. This example gives
no evidence for memory savings over a global release, since the final
leaf counts agree. The synthetic cloud is far denser than either
early cosmological patch. It does not demonstrate a physical 71 pc
resolution or convergence of a galaxy rotation curve.

The directory `/gpfs/kjhan/RAR_QUMOND/runs/peak_birth_release_1791564`
contains the two snapshots (under 85 MiB together) and no backups.
They provide restart inputs for future comparisons. To verify the compact
archive run `sha256sum --strict -c artifacts.sha256`.
