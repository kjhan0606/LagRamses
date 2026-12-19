# Where does the acceleration change?

Grammar 1791373 localized the [time resolution differences](../peak_birth_fields_1791367/)
in the early refinement runs. The calculation partitions the box by
the AMR level at the final time. The first region consists of points
whose final level differs between the two calculations. The second
region includes every other leaf that shares a face with this region
in either mesh, including periodic faces. The rest forms the third
region. The sum of squared vector differences is additive over these
three regions. The percentages below refer to this sum.

| Steps | Volume with different level | Share there | Volume in face neighbours | Share there | Share elsewhere |
|---|---:|---:|---:|---:|---:|
| 40 to 80 | 0.0122% | 70.59% | 0.0511% | 28.73% | 0.68% |
| 80 to 160 | 0.0397% | 73.60% | 0.1450% | 25.64% | 0.76% |

All changes involve L5 and L6. The difference in vector fields from
80 to 160 intervals is 1.41% over the entire box. The two global
rms amplitudes differ by only 0.0095%. In the third region the vector
difference relative to the norm there is 0.125%. The mesh levels
and gas distribution evolve together. This spatial association alone
does not isolate an error of the gravity solver.

[Map (PDF)](force.pdf) and [preview](force.png). Each pixel shows the
rms vector difference along z divided by the rms acceleration in the
whole box of the finer time calculation, in per cent. Cyan outlines
show the projection of the first region. The white square marks the
projection of the central cube used in the force comparison. A projected
outline can overlap this square even if the changed cells are outside
the cube along z. Positions are relative to the box centre in units
of box length. These are synthetic gas concentrations at early times.
