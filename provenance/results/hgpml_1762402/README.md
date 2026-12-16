# Matching NGC 4414 on identical periodic grids

Grammar 1762402 at ced7ae34. This research made use of data from WSRT HALOGAS-DR1. The [source maps, geometry, grids and QUMOND forces](../hgq_1762368/README.md) are unchanged. Observed velocities remain sealed. These are model accelerations for a single exploratory galaxy.

## Same-grid calculation

The [component calculation](../../tools/hgpml.py) builds one density from gas including helium and a second from the unit M/L stellar population, both through the [original deposition and sampling functions](../../tools/hgq.py). Solve each Newtonian potential using the same discrete periodic Poisson operator and recover the fourth-order force. The stored arrays in components.npz are ordered as gas, unit stellar contribution for each mesh and stellar height. At each of 154 sampled positions require their M/L 0.6 sum to recover the archived Newtonian field. The closure column records the maximum absolute discrepancy. Use the archived nonlinear QUMOND target at 0.6, with no rescaling of its force. The same-grid estimate supersedes the [isolated-increment approximation](../hgqfit_1762389/README.md).

## Normalization and omitted bends

Each [case](cases.csv) minimizes the sum of squared differences of 33 signed bend amplitudes with common comparator M/L between 0.5 and 0.7. The comparison is to Newtonian stars and gas plus any centred spherical halo, whose odd contribution vanishes. A different comparator height changes stellar and gas heights together. Before always denotes the original equal-height fixed M/L contrast. The shifts in M/L and RMS are relative to the earlier approximation. The [summary](summary.csv) compares the fine-grid residual to changes on doubling the box or halving the spacing, with M/L refitted. Force quantities use units of 10⁻¹⁰ m/s².

The [omitted-bend test](held.csv) fits two triples and predicts the third. The pooled omitted column in cases.csv is the RMS of all three prediction vectors. The 72 and 104 arcsec triples share two rings. The 88 arcsec triple uses disjoint rings, but beam and potential correlations remain. This is an internal sensitivity test. No independent galaxy, observed velocity, calibrated noise or statistical significance enters.

## Findings

At matched stellar and gas heights the fine-grid comparator M/L is 0.66890 for H=4 and 0.66886 for H=8. Both differ by less than 0.0007 from the isolated-increment estimates. The remaining joint RMS fractions are 33.28 and 28.96 percent. When predicting each omitted bend in turn the pooled RMS fractions are about 36 and 32 percent. The disjoint 88 arcsec bend retains 0.00934 of 0.01063 and 0.00618 of 0.00810 respectively. Its relative improvement is weaker than for the other bends. It started with the smallest absolute contrast.

The refitted grid-spacing differences are about 24 and 20 percent of the matched-height fine residuals. The unmatched-height results are sensitive to height assumptions. For example the H=4 target with an H=8 comparator reaches the M/L upper bound yet retains a larger residual than the equal-height fixed comparison. These two heights are a sensitivity exercise, not a measurement of the vertical profile. This target still fails the joint opposing-acceleration selection.

Verify with `sha256sum -c artifacts.sha256`.
