# ΛCDM startup at q_PP with a maximum level of 22

The solver finished in 528.207 s on eight ranks. The wide Morton build
read 49,970,817 particles, of which 31,772,728 started on L14. Every
entry in summary.json matches the [earlier run](../peak_qpp_first_l_1790426/)
apart from the order of rank keys. After one interval a was
0.01000222816632185. The relative error in the marked gas mass was
1.71e−14. The base mesh, cooling and sink tree checks passed. The job
wrote no snapshot or backup.

This comparison tests the reader and first step with the wide key
executable e50c782e and the higher ceiling. It does not exercise a
populated L22 mesh. The [birth and cost analysis](../peak_qpp_cost_1791268/)
explains why this deck is unsuitable for long evolution.
