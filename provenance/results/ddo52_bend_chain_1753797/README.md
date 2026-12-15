# DDO 52 full-ring acceleration contrasts

Grammar 1753797 joined the [scalar controls](../ddo52_bend_controls_1753776/reference.csv) to the [projection experiment](../ddo52_projection_1751256/projection.csv) at 64 kpc. Both use the same three radii and 64 azimuths. The six QUMOND bends and both sums of contributions agree to 1e-12 dex. [Table in dex](chain.csv) · [Log in thousandths of a dex](analysis.log)

The following changes are successive differences of the bend in log inward acceleration, in thousandths of a dex, at 0.125 kpc.

| Change | Natural | Robust |
|---|---:|---:|
| Empirical RAR to scalar simple function | −0.035 | −0.033 |
| Scalar function of the ring median to median of the local vector prediction | −0.164 | −11.231 |
| Boost after interpolation to interpolation after the three-dimensional grid boost | −2.888 | −6.282 |
| Boosted grid to periodic QUMOND | −19.879 | −9.164 |
| Total QUMOND minus empirical RAR | −22.966 | −26.710 |

The second row includes the tangential acceleration and the order of angular reduction. The third includes the vertical component at adjacent cell centres and nonlinear interpolation. The fourth combines the null modes, longitudinal projection and discrete operator difference. Two projector choices in the CSV subdivide this last row in alternative ways. Do not add the two subdivisions together.

At 0.25 kpc the last row before the total is −11.929 for natural and +0.168 for robust weighting. The sign change for robust weighting prevents a resolution-independent physical attribution. This diagnostic reuses one galaxy and no velocity measurements.
