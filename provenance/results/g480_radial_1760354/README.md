# Group 480 parent gravity at the NGC 1744 radii

Use the existing [parent snapshot](../ngc1744_parent_1758264/README.md) at z = 0. The five catalogue centres and six angular radii from 120 to 200 arcsec are fixed. The distance conversion uses 9.3 Mpc. Each calculation reproduces the earlier shell counts and checks the enclosed particle counts at R200c. Positions use the nearest periodic image. Gravity here is an isolated, unsoftened multipole expansion of particles inside one or three R200c. It omits periodic images, more distant matter and the detailed mesh response.

## Even moments

[Grammar 1760354](g480_radial_1760354/summary.txt) ran [the radial estimator](../../tools/g480_radial.py) at 50bab27d. The spherical average of inward acceleration is GM(<r)/r². For degree l, a particle at s contributes Gm/r² times its Legendre polynomial times (l+1)(s/r)^l inside r or −l(r/s)^(l+1) outside r. At s = 0 only the monopole remains. The [tensor](g480_radial_1760354/moments.csv) gives the degree-two radial acceleration divided by the monopole upon contraction with two copies of the viewing direction. Its angular RMS is sqrt(2/15) times the Frobenius norm. The null fixes particle radii and randomizes directions independently. Its RMS follows from the angular average of the squared degree-two polynomial, 1/5.

Only 3–9 particles lie inside 120 arcsec and 28–32 inside 200 arcsec. The inner monopole spans 1.73–5.18 × 10⁻¹² m s⁻². At 120 arcsec the quadrupole RMS spans 0.336–1.404 of the monopole and the isotropic RMS spans 0.417–0.864. Changing the outer cut alters the quadrupole RMS by at most 0.000778. The 30 centre-radius combinations overlap. The parent has one mass species, so its zero coarse fraction carries no information on zoom contamination.

## Opposite sectors

Even degrees cancel between antipodal samples. [Grammar 1760361](g480_odd_1760361/summary.txt) used [degrees one and three](../../tools/g480_odd.py) at 5da195ae. Use triples (120,152,184) and (136,168,200) arcsec. Subtract the log-radius interpolation of the endpoints from the middle acceleration. Apply the three weights to each particle before forming powers to retain radial correlations. A uniform acceleration cancels in this statistic.

For each degree l, let w be the resulting vector of particle amplitudes in m s⁻². The mean square over uniformly rotated apertures is the sum over particle pairs of w_i w_j P_l(u_i·u_j) times 4 times the mean of P_l over all pairs of the eleven unit rays in one sector divided by 2l+1. Here u is the particle direction. The factor four comes from the opposite sector. The isotropic reference retains only diagonal particle terms. Distinct degrees add in power. Analytic checks compare the tensor contractions to explicit pair sums.

[Results through degree three](g480_odd_1760361/moments.csv) at the three-radius cut are in units of 10⁻¹² m s⁻² below. Ranges span the five centres. The last column compares each centre with its own isotropic reference.

| Middle radius (arcsec) | Bend RMS | Isotropic RMS | Ratio |
|---|---:|---:|---:|
| 152 | 2.712–4.791 | 3.219–4.119 | 0.842–1.191 |
| 168 | 3.228–4.398 | 2.767–3.774 | 0.855–1.301 |

The cut changes the RMS by at most 7.69 × 10⁻¹⁸ m s⁻². The angular sampling scale is comparable to the measured signal. Ratios are descriptive and supply no significance test. These calculations omit higher odd degrees, disc orientation, baryon response, gas motions and the observing beam. No observed velocities enter. Repeat on evolved zoom particles with measured mass classes and force convergence before interpreting halo asymmetry. Check each subdirectory with sha256sum -c artifacts.sha256.
