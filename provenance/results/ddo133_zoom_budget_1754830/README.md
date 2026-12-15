# Can the existing redshift-zero zooms resolve the DDO 133 halo test?

Grammar job 1754830 (13 s, revision a3360d1) counted equal-mass particles
in two collisionless pilot snapshots. Both counts within R200c reproduced
the archived candidate inventories, with no coarse particles. At the
catalogued centres, only 9 of 20,341 particles in group 205 and 0 of 23,575
in group 218 fell in the 1.086–3.563 kpc shell. The four subshells contained
(0, 1, 3, 5) and (0, 0, 0, 0) particles. These are sampling diagnostics.
The smallest possible cell spans 72.49 kpc. Neither central density nor
halo shape is measurable here. Neither candidate represents DDO 133.

[Counts and mesh estimates](products/budget.csv) use the boundaries of the
[controlled quadrupoles](../ddo133_quadrupole_1754656/products/quadrupoles.csv)
at an adopted distance of 3.5 Mpc. Zone 0 combines zones 1–4.
An empty shell has undefined noise.

For unit directions u in a fixed disc frame, the mean of
3.75 (u_x − i u_y)² estimates c for angular density proportional to
1 + Re[c (u_x + i u_y)²]. Angular quadrature recovered a complex test
coefficient and the isotropic second moment 7.5. Independent isotropic
equal-mass particles give an rms modulus of sqrt(7.5/N). Requiring that
reference noise to fall below one third of a nominal 0.26 contrast
(rounded down from 0.266 for the single-zone view 0 fit) takes 999
particles per tested shell. This planning example gives no detection
significance and would be inadequate for the weaker 0.034 zone.
Correlations, centring and disc orientation need separate tests.

In the same 25 Mpc/h box at z=0, four and eight cells across each
subshell require local levels 18 and 19 (about 142 and 71 pc).
These are proposed spacings for a convergence comparison. Verify actual
refinement, angular sampling and radial and tangential forces at matched
radii in a higher-resolution pair before using a halo as a physical prior.
Do not extrapolate the unresolved central counts to size a production run.
