# Directional gas contraction in G451

At redshift 29 only one [ΛCDM peak](../g451_pair_update_1924292/local/report.json)
in the common volume contracts on average within both apertures.
We selected that position after inspecting ΛCDM. The QUMOND comparison
there cannot estimate how often either model forms a galaxy.

[Grammar job 1927860](accounting.psv) sampled cell (2066, 2019, 2000)
on the level-12 grid. The two spheres span two and four cell widths
in radius. Their proper radii grow from 0.452 and 0.904 kpc at
redshift 39 to 0.603 and 1.206 kpc at redshift 29. The centre stays
fixed in comoving coordinates. The gas can move across it.

We fit the three components of proper velocity as linear functions of
physical position with a free bulk velocity and gas mass weights.
We add the Hubble flow before fitting. The [table](strain.json) gives
the ordered eigenvalues of the symmetric velocity gradient divided
by the Hubble rate of each model. Pure cosmic expansion gives three
unit eigenvalues. Negative values indicate compression. The sum
measures the divergence of the fitted velocity field in units of H.

| Model | Redshift | Smoothed gas density / mean | Inner sphere | Outer sphere |
|---|---:|---:|---|---|
| ΛCDM | 39 | 1.960 | 0.459, 0.538, 0.794 | 0.445, 0.557, 0.791 |
| ΛCDM | 29 | 6.054 | −1.229, −0.352, 0.014 | −0.673, −0.010, 0.181 |
| QUMOND | 39 | 0.990 | 0.995, 1.009, 1.031 | 0.995, 1.009, 1.031 |
| QUMOND | 29 | 0.974 | 0.988, 1.019, 1.078 | 0.988, 1.019, 1.078 |

In ΛCDM the fitted divergence changes sign in both spheres. At
redshift 29 the strongest compression dominates the sum. Neither
sphere shows contraction along all three axes. The fit leaves rms
velocity residuals of 0.57 and 1.33 km/s. Values close to zero may
depend on centring or resolution. QUMOND shows expansion in all
directions at this site. The two models have different expansion
histories and initial density fields. This comparison cannot assign
the difference to gravity alone or establish that the gas is bound.
