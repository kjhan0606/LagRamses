# Continuous halo bounds for a warped NGC 1672 disc

Grammar 1777747 compares the nominal flat QUMOND prediction with three
NFW possibilities using the 768³, 192 kpc box force calculations from
[the warped-source study](../ngc1672_warp_compare_1777707/README.md).
The models use the same measured sky maps and the same stellar M/L.
The halo model is flat, or has a smooth +0.35 or -0.35 degree warp
peaking at the middle ring. The distinct source geometries and their
projected accelerations were recalculated. The comparison is for
mean-force equivalent speeds projected along the model major axis.
No observed velocities enter.

The NFW mass spans 3.14e12 to 1.76e13 solar masses and the concentration
offset spans -0.11 to +0.11 dex around the adopted mass-concentration
relation. One halo must fit all three radii. Monotonicity of the speed
in both halo coordinates encloses the minimum maximum mismatch using
successive rectangular subdivisions. The interval width is below
0.001 km/s. The [earlier proof and baseline](../ngc1672_continuous_1777343/README.md)
describe the monotonicity assumption. The baseline check uses the same
measured-gas case and agrees with the earlier disc-plane bounds after
projection.

| NFW source geometry | Best maximum LOS mismatch, km/s |
| --- | ---: |
| Flat | 0.9330–0.9337 |
| +0.35 degree warp | 0.5068–0.5078 |
| -0.35 degree warp | 1.4069–1.4076 |

The positive warp reduces the best possible mismatch by roughly 46 per
cent in this restricted problem. The numerical interval bounds only the
halo minimization for these three prescribed geometries and source maps.
It does not bound mesh error or observational systematics. Other warp
profiles, gas assumptions and halo shapes might match more closely.
The equivalent speeds assume circular projection and omit pressure,
streaming and beam convolution. The calculation is not a velocity-field
fit or a detection. The computational analyst's kinematic exposure is documented in
[the exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md).

Job 1777741 stopped at the baseline regression because its comparison
incorrectly used the minimum over all five gas prescriptions. The corrected
job compares the measured-gas row in both calculations. The failed log is
preserved. No simulation was repeated.
