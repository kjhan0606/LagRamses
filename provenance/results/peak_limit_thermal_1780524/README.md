# Thermal sensitivity to the expansion step cap

Use the half_step_vs_candidate block for the 28 versus 56 step test.
The earlier reference 1780046 failed pre-cooling positivity and appears
only as a diagnostic of the original scheme.

At fixed final scale factor the mass-weighted mean T/μ changed from
203.45 to 203.62 K. In 87,636 of 16,777,216 cells the fractional change
exceeded 10%. These cells contained 0.452% of the 28-step gas mass.
The RMS fractional density change was 8.21e-5 over the box. The RMS
velocity difference was 0.0166 km/s.

One of 54 preselected cells exceeded 10% in T/μ. At [162,80,123] the
values fell from 486.48 to 309.41 K, while the density decreased by
0.160% and the speed of the velocity difference was 0.211 km/s.
This location needs explicit sensitivity reporting. There is no
demonstrated thermal convergence at that point. T/μ is a temperature
proxy and the site is an Eulerian cell in the parent volume.
