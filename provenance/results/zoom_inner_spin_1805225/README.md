# How the initial gas velocity field affects specific angular momentum

At z = 99, the choice of peculiar velocity field accounts for most of the
difference in gas specific angular momentum between these initial conditions.
The two models share phases. The baryon-only QUMOND run uses prescribed
baryon-only GR transfer functions. The ΛCDM run uses standard transfers.
The two runs also have different expansion histories. The differences below
precede hydrodynamic evolution in the zooms.

| Group | Full region, j(Q)/j(Λ) | Inner region, j(Q)/j(Λ) | Inner angle (degrees) | Inner rms speed ratio |
| --- | ---: | ---: | ---: | ---: |
| 434 | 0.001746 | 0.000869–0.001088 | 35.0–39.8 | 0.001846–0.001889 |
| 451 | 0.007226 | 0.001406–0.001562 | 63.6–71.1 | 0.000745–0.000754 |
| 470 | 0.007893 | 0.004419–0.005167 | 12.9–25.4 | 0.001686–0.001757 |

The table gives magnitudes and the angle between the two vectors. Ranges
span five correlated estimates of the halo centre. They are descriptive.
We selected particles in the collisionless ΛCDM parent at z = 0 within
20.87 proper kpc for Groups 434 and 451 and 9.02 proper kpc for Group 470.
These radii come from the last measured points on the rotation curves of
NGC 2403 and NGC 1744, respectively. We traced the particles to their
initial cells and measured the gas there in both models. For Group 470
only 18 of the 36 particles in the union fall inside all five spheres.
The full regions cover all traced parent cells and exclude the zoom buffer.

## Separating mass weighting from velocity

Each parent cell contributes 4096 level-12 gas cells. We computed the
gas mass weighted mean of (r − ⟨r⟩) × (v − ⟨v⟩), using proper kpc and
peculiar km/s. We recomputed both means for each combination of fields.
In [inner.csv](inner.csv) the first letter gives the density weights and
the second the velocity field. The original pairs are ll (ΛCDM) and
qq (QUMOND). The combinations lq and ql serve only as diagnostics.

Across all 15 individual inner selections and both choices of fixed
velocity, switching from ΛCDM to QUMOND density weights multiplies j by
0.9702–1.0636 and rotates the vector by at most 1.77 degrees. With either
set of weights fixed, switching the velocity field multiplies j by
0.000868–0.004914 and rotates it by 13.2–71.1 degrees. A uniform positive
rescaling of velocities would leave the direction unchanged. The quantity
j/(r_rms v_rms) also changes. Its QUMOND to ΛCDM ratio spans 0.462–0.575
in Group 434, 1.85–2.06 in Group 451 and 2.54–2.90 in Group 470.
Both rms values use deviations from the corresponding weighted mean.

These measurements describe the input files. They do not establish which
gas will settle into a disc. Small net angular momenta can make directions
sensitive to cancellation. Before attributing any later difference in
rotation curves to gravity, check the velocity normalization and transfer
conventions independently and track how each branch changes from its own
initial state. The paired runs alone compare the combined assumptions.

## Verification

Grammar job 1805222 stopped during Python startup. After isolating the
interpreter, job 1805225 completed in 29 seconds at revision 82735fefe.
All six [full-region vectors](../zoom_initial_gas_spin_1804517/spin.json)
agree within relative tolerance 1e-10 and absolute tolerance 1e-12.
Every [parent gas mass fraction](../zoom_gas_origins_1803870/) agrees
within relative tolerance 1e-12. The script also checks all
[inner memberships and counts](../zoom_inner_origins_1804608/) against
the traced IDs and the parent catalogue. The [summary](summary.txt)
lists the intersection and union separately from the five centre choices.

Run sha256sum -c artifacts.sha256 here to verify the archived files.
The input manifest refers to /gpfs/kjhan/RAR_QUMOND/analysis/zoom_inner_spin_1805225.
