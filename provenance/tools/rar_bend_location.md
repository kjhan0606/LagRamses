# Signed features within fixed ring pairs

Run rar_pilot_curvature.sbatch REV --locations on Grammar after approval.
The default invocation preserves the curvature summary without location fields.
Inputs come from the original NGC 7793 H-alpha and DDO 154 pilot selections.
The two DDO 154 speed series are alternative reductions. Repeated covariance
labels share the same location calculation. Overlapping windows, grids,
anchors and error assumptions do not add independent galaxies.

The balanced contrast cancels quadratic trends in log radius. Recover the
original disjoint triples before measuring unscaled chord residuals. Each
residual is the central log acceleration minus linear interpolation in log
radius between the endpoints. The radius term cancels, so the same residual
follows from twice the log speed. A positive value means a point above the
chord. Unscaled residuals depend on window width and can include smooth
curvature. Report the two central radii without interpolating a peak.

For inner and outer residuals I and O, the signs of I+O and I-O identify
the larger absolute residual and its direction. Both positive gives inner up,
both negative gives inner down, positive then negative gives outer up, and
negative then positive gives outer down. Return null if either interval
touches zero within 1e-12 dex. Null includes conservative bounds too broad
to decide. Stored intervals have lower and upper endpoints in dex.

Apply each sum and difference directly to the log endpoints of the quoted
speed box. Bound the NFW projections over the mass and concentration domain
using half-cell variations around each nearest corner. The box carries no
probability interpretation. A common label across a whole halo family
certifies a conditional prediction. Different unresolved pairs cannot be
assigned separately optimized haloes to claim a joint match. No label
establishes agreement in amplitude, a blind prediction or a comparison to
a cosmological hydrodynamic population.

## Radial trends and residuals

For each halo, whiten the log acceleration difference by the Cholesky
factor of the assumed covariance. Orthogonalize the constant, log radius,
and squared log radius in that order in the same metric. The slope power
measures the improvement from adding a tilt to a constant. Curvature power
measures the subsequent improvement from adding the quadratic term. The
balanced pairs are orthogonal to all three fitted terms. Check closure
against adjacent differences before computing fractions.

In curvature.json, slope_in_shape and curvature_in_shape divide those
two powers by the full free-normalization squared distance. To remove a
free tilt as well, subtract slope power only. bend_after_slope uses that
remaining power as denominator. Its denominator_distance_min_bounds
brackets the smallest model distance after allowing a normalization and
tilt. bend_in_nonquadratic additionally removes the fitted quadratic.
The tilt is a sensitivity test, not a measured inclination error or a
physical model for gas support.

The lower and upper fields enclose each fraction over continuous halo
mass and concentration offset. sample_min and sample_max give attained
values on the mesh. All four fields are null if a zero denominator cannot
be excluded numerically. Extrema from different fractions need not belong
to one halo. Use min_shape_node_squared for an additive decomposition at
one sampled halo. Distances here describe differences between predictions,
not residuals from a measured speed profile.
