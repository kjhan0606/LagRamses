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
