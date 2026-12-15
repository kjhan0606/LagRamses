# Gravity increments sampled along the original QUMOND seed trajectory

Grammar 1755518 used revision 08662d2. At each of the ten kick evaluations
on steps 3–7, preserve the exported density, the position of the physical
body and its cloud width. Sum the two accelerations times half the recorded
step length. The original force samples reproduce the recorded changes
in velocity across each gravitational update. No accretion impulse enters.

| Calculation | Maximum single-force difference | Difference in summed velocity increment |
|---|---:|---:|
| Uniform 128³ | 0.132% | 0.130% |
| Original compiled AMR | 8.492% | 8.397% |
| L5/L6 coverage (6,4) centred at birth | 0.765% | 0.760% |
| Same coverage, recentered at each evaluation | 0.765% | 0.740% |

All comparisons use direct integration over the physical cloud on the
uniform 256³ solution of the same density. The last column compares the
norm of a vector difference to the norm of the summed reference vector.
The difference between the two refined percentages is smaller than the
reference shift. This single short trajectory provides little evidence
for moving the refinement centre. It cannot test long-term drift or
backreaction of a different force on the gas and the trajectory.

[Vectors in table order with uniform 256³ inserted second](impulse.json)
· [Definition of the refinement widths](../qumond_pad_1755472/README.md)
