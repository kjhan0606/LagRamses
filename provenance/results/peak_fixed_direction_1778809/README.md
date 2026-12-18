# Direction of the compensated peculiar acceleration

Grammar 1778809 reproduced the [common scalar fit](../peak_fixed_ratio_1778806/).
For each position let F and G be the magnitudes of the QUMOND and
Newtonian baryon vectors, and u and v their unit directions. For the
positive best-fit coefficient a, the squared error is exactly

    |F u − a G v|² = (F − a G)² + a F G |u − v|².

We sum each term over the 343 positions. The angular share is the
second sum divided by the total squared error. The code checks this
identity at each position and tests aligned and rotated inputs.

At 729 pc, the common fit gives the following results. Centring
subtracts the mean vector of each model over positions after the
inner and outer aperture averages have been differenced. The fit is
then repeated. Each residual is relative to the QUMOND norm in its
own row. Angles are medians over positions.

| Mesh | Fields | Relative residual | Angular share | Median angle |
|---|---|---:|---:|---:|
| L13 | Original | 34.83% | 96.52% | 20.32° |
| L14 | Original | 34.85% | 96.51% | 20.33° |
| L13 | Centred | 28.13% | 75.35% | 15.12° |
| L14 | Centred | 27.91% | 74.99% | 15.03° |

At L14 a separate nonnegative coefficient for every site leaves a
34.81% residual. Fitting only the magnitudes with one coefficient
gives 1.80%. The common vector contributes 99.784% of the QUMOND
sum of squares. The centred residual therefore amounts to about
1.30% of the original QUMOND norm. The two normalizations answer
different questions.

The sites sample a single coherent region at z about 98.25. Filtering
and multiplying by a spatially varying scalar need not commute. A
misalignment of the filtered fields cannot by itself exclude a local
algebraic relation in the underlying fields. Neither field measures
circular motion in a disc. Use the same decomposition at step 160
before drawing conclusions about evolution.
