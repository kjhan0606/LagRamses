# DDO 154 radial velocity-error sensitivity

The local acceleration contrast is the middle value of $\log_{10}(V^2/R)$ minus its linear interpolation from the endpoints in $\log_{10}R$. The three preselected catalogue radii are 1.97, 3.95, and 5.92 kpc. The corresponding SPARC velocity and error pairs also identify rings at 120″, 240″, and 360″ in the original Carignan and Beaulieu table. At 4.04 Mpc these correspond to 2.350, 4.701, and 7.051 kpc. For Iorio et al., interpolate the pressure-corrected circular speeds linearly from their native angular rings before forming the contrast. [Original angular matches](../ddo154_littlethings_inputs_20261202/README.md) · [SPARC](https://astroweb.case.edu/SPARC/) · [Iorio et al., section 4.3](https://arxiv.org/html/1611.03865)

| Radii | Velocities | Contrast (dex) | Diagonal σ (dex) | σ over all correlations (dex) | Contrast within ringwise error box (dex) |
|---|---|---:|---:|---:|---:|
| SPARC catalogue | SPARC | +0.10539 | 0.01679 | 0.00728–0.02410 | +0.08154 to +0.12975 |
| SPARC catalogue | Iorio | +0.10394 | 0.03184 | 0–0.06800 | +0.03657 to +0.17265 |
| Original angles | SPARC | +0.10572 | 0.01677 | 0.00723–0.02408 | +0.08188 to +0.13006 |
| Original angles | Iorio | +0.11426 | 0.05805 | 0–0.09391 | +0.02104 to +0.20908 |

At the catalogue radii the photometry-calibrated spherical NFW reference with the tabulated SPARC baryon force gives +0.03630 to +0.04684 dex. The lowest SPARC contrast in the error box is 0.03471 dex above that range. The Iorio error box overlaps the reference range. All four boxes retain a positive contrast. A direct comparison on the original angular radii requires a baryonic force calculated at those radii. These results constrain the fixed spherical reference and leave halo response, changes to the gas profile, and radial velocity systematics open. [NFW reference](../ddo154_photometric_halo_20261203/README.md) · [Prepared force calculations](../ddo154_fixed_source_inputs_20261202/README.md)

For each native ring let $u_i=\sigma_i |\partial C/\partial V_i|$ for contrast $C$. For fixed marginal errors the linearized standard deviation ranges from $\max(0,2\max_i u_i-\sum_i u_i)$ to $\sum_i u_i$. A positive semidefinite correlation matrix represents inner products of unit vectors, so these limits follow by cancelling or aligning the vectors of lengths $u_i$. The error box instead varies each native velocity within its quoted error and computes the extrema of the full logarithmic contrast. The three sampled speeds have disjoint native supports and the contrast is monotonic in each contributing speed, so the extrema occur at two specific corners of the box. These deterministic bounds carry no joint confidence level. The two SPARC rows reuse the same velocities.

A coherent change from 67.9° to either 66.8° or 69.0° shifts the Iorio contrast by less than 0.00011 dex when the pressure contribution to $V_c^2$ is held fixed. A uniform velocity or distance rescaling cancels from the contrast if the same rings are used. Radius-dependent inclination, beam smearing, and pressure-model errors can change the shape and are outside the bounds. [Iorio et al., Table 2 and section 4.3](https://arxiv.org/html/1611.03865)

The published THINGS curve gives smaller central contrasts and error boxes that include zero. Varying the amplitude of the Iorio pressure correction at fixed shape has a smaller effect than exchanging the two reductions. [THINGS cross-check and pressure sensitivity](../ddo154_things_feature_20261203/README.md)

The [machine-readable result](summary.json) records the input hashes. Reproduce it from the lagRamses checkout with the archived observation files.

```bash
python provenance/tools/ddo154_feature_uncertainty.py \
  ../../data/sparc/MassModels_Lelli2016c.mrt \
  provenance/results/ddo154_littlethings_inputs_20261202/cb1989_table6.csv \
  ../../data/littlethings/iorio2017/ddo154_onlinetab.txt \
  provenance/results/ddo154_photometric_halo_20261203/summary.json \
  NEW_SUMMARY.json
```
