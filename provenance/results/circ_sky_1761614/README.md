# Circinus W1 radial profiles under alternative foreground gradients

Grammar 1761614 at f0c8e41a uses the [registered W1 image](../lvhis_wide_1761221/README.md), [integrated gas projections and stellar kernels](../lvhis_ring_1761575/README.md) and no observed velocities. The [analysis](../../tools/circ_sky.py) reproduces the signed flat-background luminosities to relative tolerance 10⁻⁸. The sky annulus at 1.02 to 1.10 times the tabulated H I radius has twelve sectors. Fit the sector median or clipped mean as a plane in east and north at the sector centroids, giving each sector equal weight. Refit after dropping each opposing sector pair. [Residual RMS](sky.csv) includes all twelve sectors even when two were omitted. This is a diagnostic of the sensitivity to a smooth gradient and cannot identify individual foreground stars.

Subtract each plane pixel by pixel and recompute the corresponding robust light estimator in 8 arcsec elliptical rings. [Light totals](light.csv) are signed estimates in 10⁸ W1 solar luminosities per Mpc². The negative column records the absolute sum in negative bins. For positive totals only, set negative bins to zero and rescale positive bins to preserve the signed integral. This explicitly assumes a nonnegative axisymmetric light distribution within 1448 arcsec. It does not restore the measured angular structure. A nonpositive total invalidates the reconstruction.

Each sky model has 32 [trials](trials.csv) from four origin labels (two coincide), two light estimators, two softenings and M/L of 0.5 or 0.7. At each of 55 middle radii separated by 16 arcsec, use three rings spaced 192 arcsec apart. Require positive inward accelerations and a maximum opposing log ratio of 0.05 dex over all 33 pairs. The [summary](summary.csv) counts trials with any acceptable triple and gives the union and intersection over trial labels. Invalid reconstructions preclude a common pass. These trials overlap and do not estimate a probability.

## Results

For the median, the fitted gradient is 0.017 DN east and 1.977 DN north per H I radius. The sector RMS decreases from 1.572 to 0.562 DN. The clipped analogue decreases from 1.634 to 0.596 DN. The nominal plane leaves a negative-bin sum of 3.93 compared with signed total 29.62 for the median at the survey centre. The nonnegative reconstruction is therefore a substantive assumption.

All 256 trial labels give positive light totals and at least one match. The common intersection is the 17 middle radii from 392 through 648 arcsec at 16 arcsec intervals. The additional flat-sky match at 840 arcsec fails under the full plane. Background and origin variants give signed totals from 24.14 to 33.94 across all models and methods.

The seventeen overlapping triples are a single exploratory window. Axisymmetrizing the stellar map enforces identical stellar accelerations at opposing points. Retain these radii for a check with angular structure, independent foreground treatment and beam effects before considering kinematics. The original angular resolution criterion remains unmet. This test cannot discriminate gravity laws or establish an independent sample.

Verify with `sha256sum -c artifacts.sha256`.
