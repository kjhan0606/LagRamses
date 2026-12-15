# DDO 133 centre transfer with fixed sky apertures

Grammar 1754644 used d91b1cf. We kept the [P3 spectral injection](../ddo133_shellnoise_1754630/) sky apertures, brightness weighting, noise placements, line width and 60 Myr injection age. The alternative uses the Iorio mass deprojection and gas profile. Its model centre is displaced from P3 by 12.989 arcsec east and 13.708 arcsec south. We translate the emitter coordinates in the disc plane while keeping the beam and output locations fixed. At most 0.695% of the beam weight falls outside the simulation domain and is removed before renormalization. Both intrinsic trajectories reproduce the [Iorio third harmonics](../ddo133_shellflow_1754603/) to 1e−10 km/s.

The comparison searches 10–120 Myr for each law. We verified the eight P3-only free-age counts against the earlier trial. Each entry below gives the number of correct forced classifications for QUMOND and for the nonnegative spherical fit, respectively, out of 144 placements each. The local statistic removes the mean and log-radius slope from each quadrature.

| Injection centre | Candidate centres | Natural local | Robust local |
|---|---|---|---|
| P3 | P3 | 143 / 130 | 132 / 86 |
| P3 | Iorio | 144 / 17 | 143 / 51 |
| P3 | Both | 144 / 119 | 137 / 78 |
| Iorio | P3 | 131 / 70 | 118 / 82 |
| Iorio | Iorio | 144 / 116 | 141 / 71 |
| Iorio | Both | 141 / 126 | 135 / 85 |

Under the full third harmonic both-centre searches recover all synthetic labels. A wrong fixed centre can bias a forced choice toward QUMOND, especially after detrending. Both-centre searches include the true injection model. The two weighting schemes and overlapping placements do not represent independent observations. No measured galaxy velocities entered.

[Counts and margins](products/scores.csv) · [Iorio recoveries](products/recoveries.npz)
