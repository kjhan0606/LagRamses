# DDO 154 first step on the finer grid

Grammar 1894748 completed all three [initial checks](../../iv_live_grid.md)
on 30 December 2026. All branches used 256³ cells, a 20 kpc box,
the same gas and stars, and the CPU binary from c535cd66f.
Each 3,585,642,944 byte dump existed only in a private temporary
directory on the compute node. The three snapshot manifests record
the files read during verification.

| Model | Time (Myr) | Relative L2 vs initial field | Relative L2 vs updated field |
| --- | ---: | ---: | ---: |
| [Weak QUMOND](weak/report.json) | 0.0620712 | 1.646e-12 | 4.989e-5 |
| [Strong QUMOND](strong/report.json) | 0.0620731 | 1.003e-12 | 8.912e-5 |
| [Newtonian with halo](halo/report.json) | 0.0620724 | 7.330e-13 | 1.311e-5 |

The force in the snapshot precedes the gas update. The comparison
with the initial source tests the compiled uniform solver against
the same discrete operator. The comparison with the updated source
measures temporal offset. Both density and internal energy remain
positive. Relative mass changes do not exceed 1.2e-16.

The [restriction test](restriction.json) averages blocks of eight
fine cells using conserved quantities. Relative L2 differences
against the coarse gas are 2.83e-8 in density, 3.94e-8 for each
in-plane momentum and 4.60e-8 in total energy density. The vertical
momentum is exactly zero. Relative maximum errors lie below 1.3e-7.

These checks qualify the [grid comparison](../iv_grid_1894762/)
for this particular adiabatic disc. They do not test refinement
interfaces or cosmological initial conditions.
