# How much of the force difference follows the moving mesh?

Grammar 1791389 used the three [final snapshots](../peak_birth_fields_1791367/)
that formed stars. We assigned each star to a uniform periodic grid by
exact overlap with its cube of side 1/64 box length. Each AMR leaf has
constant gas density within its volume. The gas and star mass sums agree
with the original inventories. The 64³ calculation averages the 128³
source before solving. Each grid uses two periodic Poisson solves with
the QUMOND source evaluated on faces. The maximum relative residual was
below 6e−14. The Newtonian field used in this calculation has no CDM.

The figures here supersede runs 1791379 and 1791385. Those runs used
3.0856776e24 cm per Mpc from amr/constants.f90. The executable actually
links [patch/cuRamses/units.f90](units.f90), which uses 3.08e24.
The [build command](unit_build.txt) and file digest were checked against
build 1782859. This correction affects only the independent field solve.

## Time resolution

The table gives the norm of the vector difference divided by the norm
of the field with the shorter time step. The region labelled centre
is the central cube with side 1/8 of the box length.

| Steps | Native AMR | Common 64³ | Common 128³ | Native centre | Common 128³ centre |
|---|---:|---:|---:|---:|---:|
| 40 to 80 | 0.5602% | 0.0259% | 0.0341% | 0.0590% | 0.0606% |
| 80 to 160 | 1.4123% | 0.0149% | 0.0263% | 0.0527% | 0.0471% |

On both common meshes the change becomes smaller as the time step
decreases. The full native difference grows. The [map](../peak_birth_map_1791373/)
locates most of its squared norm at changes between L5 and L6 and
their face neighbours.

## Matching spatial averages

Let A and B be the native accelerations and U and V the two uniform
128³ solutions. Let P and Q average over the original AMR leaves
and assign the resulting vector to the entire leaf. The following
identity separates the difference A − B into three vectors.

* Geometry contributes (P − Q)(U + V)/2.
* The change in the field at fixed averaging contributes (P + Q)(U − V)/2.
* The remaining term is (A − PU) − (B − QV).

Each signed projection is the dot product with A − B divided by the
squared norm of A − B. The projections sum to one by construction.
The terms are correlated, so these numbers do not partition a variance.

| Steps | Geometry | Field at fixed averaging | Remainder |
|---|---:|---:|---:|
| 40 to 80 | 77.38% | 0.34% | 22.28% |
| 80 to 160 | 75.48% | 0.04% | 24.49% |

At each endpoint the difference between native forces and the uniform
solution averaged over the corresponding leaves is 4.11 to 4.15% of
the norm of that averaged solution. The comparison includes differences
in operators, spatial resolution and how the two solves represent the
source. It cannot establish an absolute error of the AMR solver.
The common grid also lacks the unresolved gas structure within coarse
cells. No inference about the RAR or galaxy rotation follows from this
synthetic collapse. For an evolved disc, compare both fields on common
radial bins and record the mesh coverage of each bin.
