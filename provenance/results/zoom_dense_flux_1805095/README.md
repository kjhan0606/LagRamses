# Which faces remove thermal energy in the dense QUMOND test?

Grammar 1805095 replayed [1805007](../zoom_gas_predictor_1805016/1805007)
with a private build from revision 5df6b9cf. Both integrations stopped
during update 26. The four [corner cells](../zoom_negative_faces_1805101)
had identical gravity records. The replay job failed a byte comparison
because the x momentum of cell 1243 differed by 1.19e-18. Grammar 1805102
checked all entries with a 2e-17 absolute tolerance, requiring exact
agreement for the four affected cells. It used revision 77479f53. The
COMPLETE marker applies to this analysis only.

Each row in faces.tsv gives the cell ID and axis followed by six vectors
of density, three momentum components and total energy density. The vectors
give the original state, the state before updating this axis, the two
original face fluxes and the same two fluxes for slope_type=0. Fluxes
include dt/dx. The update adds the lower flux and subtracts the upper one.
All 64 leaves on level 6 belong to one rank. The six fluxes reconstruct
the state before the gravity kick to within 2.28e-13 in code units.

For initial velocity v, a signed flux increment contributes
dE − v·dp + |v|² dρ/2 to the linear part of the thermal energy change.
The remaining term is −ρ_final |v_final − v|²/2. In each corner that
failed, all three faces towards coarser gas made positive linear
contributions. The largest negative term came from the x face shared
with another level-6 cell, between −3.78e-8 and −3.75e-8. The quadratic
term was below 2.0e-10 in magnitude. Coarse neighbours still influence
the reconstructed states.

## Single-update test on the recorded states

We evaluated the piecewise constant HLLC flux on the same input stencil
and applied its difference with opposite signs to each pair of cells.
The net changes in mass, momentum and total energy were below 1e-13 in
the sum of conserved densities over these equal volumes. No boundary
flux changed. The minimum internal energy densities are in code units.

| Shared faces changed | Minimum over 64 leaves | Nonpositive cells |
| --- | ---: | ---: |
| None | −2.659e-8 | 4 |
| Four normal to x | 9.911e-9 | 0 |
| Four normal to y | −1.197e-8 | 4 |
| Four normal to z | −1.148e-8 | 4 |
| All twelve adjacent internal faces | 3.961e-8 | 0 |

The orientation depends on the input flow. This comparison measures one
update and provides no reason to favour an axis in the solver. The run
used a dense synthetic gas field. Neither the production code nor any
queued galaxy zoom changed. The original manifests refer to the run
directory in policy.txt and to /gpfs/kjhan/RAR_QUMOND/analysis/zoom_dense_closure_1805102.
