# Can DR1 ring dipoles distinguish rotation curve shapes?

Grammar 1773967 used the [six DR1 mock galaxies](../rar_p2_wallaby_mockvel_1769270)
with no observed velocity data. The table gives forced choices correct out
of 768 surveys for each true family. S and F denote the constant star
formation and formed mass input prescriptions. The classifier mixes the
two prescriptions equally in likelihood space once for the survey.

| Noise | Template | S QUMOND | S NFW | F QUMOND | F NFW |
|---|---|---:|---:|---:|---:|
| Beam, independent channels | Full | 638 | 656 | 660 | 655 |
| | Linear | 377 | 448 | 366 | 458 |
| | Knots | 362 | 441 | 356 | 444 |
| Beam autocorrelation, Hanning | Full | 521 | 563 | 563 | 566 |
| | Linear | 375 | 453 | 365 | 456 |
| | Knots | 360 | 448 | 360 | 447 |

With correlated noise the mean of the two class accuracies is 70.6% (S)
or 73.5% (F) for the full dipoles. It falls to 53.9% or 53.5% for linear
templates and 52.6% or 52.5% for knots. NFW is chosen more often in
the projected tests. The same draws and noise enter multiple rows.
These are conditional mock accuracies without an inconclusive category.

## Observable and checks

We project two additive contributions to the gas streaming speed through
the inclination, brightness map, telescope beam and ring weights. Linear
uses a constant and radius across all emission. Knots defines these two
functions at the ring centres, interpolates from zero at the origin and
holds the last value outside. The templates assume complete line coverage.
The mock data include pressure support and the finite channel response.
The projection removes these streaming templates exactly in the linear
first moment limit. It cannot remove every trend in circular speed.

For each galaxy and noise model, transforms.json maps signed dipoles to
unit covariance coordinates. The last two methods remove the template
span by QR after whitening, leaving seven coordinates across 19 rings.
We checked direct convolution against the adjoint, template cancellation,
and unit covariance. Job 1773964 omitted the Jacobian in an absolute
likelihood check. The corrected job verified the full likelihood in
the original measure. The common Jacobian cancels in model ratios.

The 768 library and 768 evaluation draws are disjoint. Galaxies in the
same distance group share draw indices. Rotation signs are marginalized
separately. The [earlier experiment](../rar_p2_wallaby_cross_1773764)
modified the intrinsic curves around a shared midpoint and used multiple
spectral components. Here the original predictions enter one fixed linear
operator per galaxy. The difference across experiments cannot be attributed
to projection alone. These six sparsely sampled mocks offer little evidence
that first moments alone can discriminate local structure. Prioritize
galaxies with more independent radial resolution elements and test full
spectra before opening observed velocities. NFW here is a conditional
halo prescription, not a hydrodynamical ΛCDM prediction.
