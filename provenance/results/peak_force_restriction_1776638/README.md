# Volume-averaged L14 zoom forces versus a new base-grid solve

Grammar 1776638 read [step eight](../peak_dual_series_1776625/) and
averaged the leaf acceleration onto the 256³ grid. The relative L2
difference from the stored L8 field was 5.10 × 10⁻¹⁷. We solved QUMOND
again on the averaged gas density using a periodic FFT. Both relative
Poisson residuals were below 1.5 × 10⁻¹².

| Sample | Relative L2 difference from new solve | Vector cosine |
|---|---:|---:|
| Whole box | 0.00001066 | 0.99999999994 |
| Radius 2 base cells | 0.002919 | 0.99999799 |
| Radius 4 base cells | 0.004498 | 0.99999656 |

We removed each sphere's mean acceleration separately. The stronger
local differences show why a global RMS comparison can miss a change
near the target. These are comoving apertures of 0.78125 and 1.5625 Mpc/h
at a = 0.01007596192. They do not measure a galactic rotation curve.
Averaging and solving for the nonlinear field need not commute.
See the [uniform control](../peak_force_restriction_1777544/).
