# Signed long waves and absolute power in the L14 initial force

Grammar 1780986 used the archived 100 Mpc/h noise, both signed transfer
tables, both MUSIC configurations and the two z = 99 input density grids.
The code checks their hashes and independently regenerates the noise.
It evaluates the Fourier series at L14 cell centres around the original
parent site (210, 232, 191). No amplitude or shift was fitted. Both
fields use the same Newtonian gas kernel at the [343 sites](../peak_seed_force_audit_1780958/).

At 729 pc, the table gives the vector difference norm divided by the
zoom norm, plus the projected norm divided by the zoom norm. The
wavelength threshold is comoving. The filters use the common early
comparison scale factor. The modes need not be orthogonal in this patch.

| Minimum wavelength (Mpc/h) | Q relative error | Q norm ratio | LCDM norm ratio |
|---:|---:|---:|---:|
| 25 | 0.31445 | 1.06904 | 0.00077 |
| 12.5 | 0.001365 | 1.00013 | 0.00336 |
| 6.25 | 0.000561 | 1.00008 | 0.00338 |
| 3.125 | 0.000521 | 1.00003 | 0.01436 |

Long waves alone reproduce the local Q seed force to high accuracy
in this patch. They miss most of the LCDM gas signal. The two initial
fields therefore probe different spectral ranges despite identical
spatial filters. This test cannot predict their nonlinear evolution.

For k in h/Mpc, CAMB stores the density transfer divided by (hk)^2.
Equating the power in MUSIC units to primordial curvature power gives

    (2π)^3 p k^ns T² = 2π² As (hk/kp)^(ns−1) (hk)^4 T² / k³
    p = As h^4 (h/kp)^(ns−1) / (4π).

Here kp = 0.05 per Mpc, h = 0.6736 and ns = 0.965. At As = 2.1e−9,
p = 3.14114237836e−11. Both MUSIC files specify p = 3.02318319258e−11,
corresponding to As = 2.02113879e−9. The common factor 0.981044 in
linear amplitudes cancels in the initial ratio. It need not cancel
after nonlinear evolution. Keep the pilot normalization explicit.
A comparison at the CAMB reference amplitude requires new matched
inputs and evolution. Do not rescale evolved fields.
