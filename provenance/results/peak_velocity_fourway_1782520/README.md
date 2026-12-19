# Matched gas dynamics and the initial gas field

Calibrated runs at a = 0.01007596192292711 use the original gas field
(QUMOND 1782177, Newtonian baryons 1782256), the velocity exchange
(1782431, 1782432), and ΛCDM 1782345. The exchange uses ΛCDM baryon
velocities with a single momentum offset on the baryon-only density
and expansion history. See [the reader comparison](../astra_velocity_reader_1782424/).
It breaks the primordial density–velocity relation.

[1782436](../peak_velocity_interaction_1782436/summary.json) gives RMS
spatial velocity increments (m/s) across the 128³ cube. The interaction
subtracts the original Q−N vector response from the exchanged response
before differencing in space and taking the norm.

| Separation in cells | Q−N | Exchanged Q−N | Interaction | Full Q−ΛCDM |
|---:|---:|---:|---:|---:|
|1|0.04630|0.10794|0.09157|233.85|
|4|0.18519|0.34060|0.25213|820.39|
|16|0.74076|1.13291|0.66530|2522.58|

On the inner 96³ cells 1782520 uses the corrected baryon mean. The RMS
density response changes from 2.394e-7 to 6.696e-6 on exchanging velocities.
Its centred correlation across the two velocity choices is 0.00149.
The RMS interaction in velocity is 6.659 m/s, falling to 1.286 m/s after
subtracting its mean. The difference depends on the spatial statistic.
None of these ratios assigns a fraction of variance to gravity.

[1782601](../peak_density_growth_1782601/summary.json) gives the original
density histories. [1782815](../peak_power_gradient_1782815/summary.json)
gives the mass-weighted velocity–acceleration covariance. At width 128
the residuals after removing means and linear trends are 1.202e-15,
1.499e-16 and 1.483e-8 W/kg for Q, N and ΛCDM. These instantaneous
values also depend on the initial fields and expansion history.

[1782778](../peak_sequential_cell_compare_1782778/summary.json) compared
the earlier and sequential QUMOND checkpoints over all 47,607,589 leaves.
The largest component RMS difference relative to the reference RMS for
gravity is 3.79e-13 or less. Both the executable and source mode changed.
There were no births. This test cannot validate feedback at later times.
These directories archive compact results. Original manifests refer to
the staged source files in the Grammar analysis directories.
