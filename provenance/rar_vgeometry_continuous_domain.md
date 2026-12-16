# Continuous halo search for the fixed Paper III apertures

We retain the two NGC 2403 annuli centered at (R, |z|) =
(3.79, 0.75) and (1.36, 2.25) kpc, each with a full width of
0.50 kpc in both coordinates. The observable uses the
antisymmetric vertical force under reflection through the disc,
a volume average over the positive-height annulus, and division
by the central height. The minimum QUMOND prediction from the
previous baryonic scan is an outer-to-inner ratio of 1.23564.

Grammar job 1765357 searches uniform triaxial ellipsoids with
continuous semiaxes, tilts, and twists. The in-plane displacement
has magnitude at most 1 kpc and arbitrary azimuth. The vertical
displacement lies between -1 and +1 kpc. The minimum short-to-long
axis ratio is 0.681632. The previous finite grid fixed the
direction of the in-plane displacement relative to the tilt.
The new searches use independent random starts plus the previous
maximum and reevaluate candidates with stronger quadrature.
They can produce a counterexample, but a finite search cannot
certify the global maximum.

For this bounded offset domain, semiaxes longer than 7.955 kpc
cannot create a ratio different from one. In detail, the Euclidean
distance from the halo centre to any point in either annulus
or its reflection is bounded by

\[
d_{\max}=\max_i\sqrt{(R_i+0.25+1)^2+(|z_i|+0.25+1)^2}.
\]

If the longest semiaxis exceeds d_max / 0.681632, the inscribed
sphere contains both apertures and their reflections for all
orientations. The interior field of a uniform ellipsoid is linear.
The reflection removes the constant term from the displacement
and the in-plane cross terms, leaving the same vertical coefficient
for both apertures. The normalized volume means are therefore equal.
The numerical search retains a wider upper radius of 30 kpc.
Extending beyond that radius cannot raise the maximum within
this family. The lower radius bound of 0.1 kpc and the continuous
region within the search limits still require separate treatment
for a rigorous upper bound.
