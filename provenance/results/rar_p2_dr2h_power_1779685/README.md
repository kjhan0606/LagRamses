# How many independent spectra would resolve the local speed contrast?

Grammar 1779685 used synthetic spectra for WALLABY J130235−113803.
The runner reproduced the [six- and five-ring diagnostics](../rar_p2_dr2h_quadratic_1778380/)
and their noise targets byte for byte. No observed velocities were used.

Assume the exact templates, nuisance parameters and spin are known.
For one fixed direction of testing, let d be the distance between
the two model means after whitening by the common spectral covariance.
Under independent Gaussian noise the normalized likelihood statistic
has unit variance and means 0 and D, where D² is the sum of d² across
sources. Conditional power is Φ(D−z) at a one-sided threshold z.
Forced choice with equal prior probabilities gives Φ(D/2) instead.

The table reports approximate counts for 80% mean power. Each synthetic
source draws independently from the same 1024 pairs for that stellar
prescription. This assumes copies of one observing design and geometry.
It is not an empirical distribution of galaxies.

| Stellar prescription | Rings | Full, size 0.05 | Local, size 0.05 | Local, one-sided 3σ |
|---|---:|---:|---:|---:|
| Constant SFR | 6 | 2 | 78 | 186 |
| Formed mass | 6 | 1 | 33 | 78 |
| Constant SFR | 5 | 2 | 275 | 655 |
| Formed mass | 5 | 2 | 44 | 105 |

Local means subtracting a quadratic from the intrinsic speed difference
before beam convolution. Five rings also removes the central contrast
and measurement. The full comparison includes broad differences that
a different halo or stellar model might absorb. NFW here describes a
parametric halo. These counts cannot be used for a cosmological LCDM
hydrodynamic prediction or as evidence for either gravity model.

In power.csv, n80 is the first crossing among 16,384 simulated sequences.
The first draw is stratified over all pairs. mc_se describes Monte Carlo
variation at the crossing, not astrophysical uncertainty. The column
necessary_n gives the count obtained by substituting E[d²] for each
source. Future runs label it mean_information_n. Jensen's inequality
gives a lower bound only for the concave cases.
For the two significance tests the second derivative with respect to
information has the sign of zD−D²−1. This is nonpositive at z=1.645,
but can be positive at z=3. Use the mean-information count only as a
benchmark for the 3σ rows. Sampling errors can shift a crossing by a
source. No correction for searching over directions or features applies.

The [imaging inventory](../rar_p2_ring_inventory_1778409/) offers few
well-resolved candidates. Select independent sources for their predicted
local spectral separation and robustness to central masking before
inspecting velocity data. A ring count alone does not measure sensitivity.
