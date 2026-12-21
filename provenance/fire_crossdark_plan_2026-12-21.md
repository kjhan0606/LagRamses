# Predicting vertical gravity without the target dark matter distribution

The [joint moments](fire_jointstars_2026-12-21.md) used the actual halo
of each FIRE-2 galaxy. Here we ask whether another halo predicts the
vertical moment at the measured in-plane moment. We have already seen
the native forces and motions in all eight galaxies. This is internal
cross-validation. It cannot substitute for an independent sample.

## Fixed calculation

At snapshot 600, use the same 20 kpc sources, neutral gas axes,
250 pc smoothing, grids, stellar weights and Cartesian momentum
equations. Use 13 cylindrical centres from 4.25 to 10.25 kpc.
Use a vertical half-width of 3 kpc, with 2 and 4 kpc checks.
Include all windows with 100 effective stellar masses. This cut
uses the stars alone. Report the previous eligibility separately
because it used information on the target dark field.

1. Take the Newtonian dark potential from each donor independently.
   Average the radial and vertical accelerations over azimuth about
   its gas axis and reflect about the midplane. This removes any
   assumed relative azimuth and choice of upper side. Place each
   target stellar distribution in that frame, at fixed physical
   radii. Do not rescale lengths. Measure the centred stellar
   moments of the donor field on those stars. Check against the
   original three-dimensional moments before symmetrizing each
   galaxy's own halo. Compare 128 and 64 angles and spacings of
   0.0625 and 0.125 kpc in the field table. Check both mesh changes.
2. Let α be the ratio of the vertical to the in-plane dark moment
   on the target stars. Hold out the entire target galaxy. Take
   the median α from the other seven hosts at each window. Report
   the range and the median using only other Core hosts. Include
   two controls, an azimuthally averaged version of the target's
   own halo and a spherical halo with constant circular speed.
   Test which conclusions change across donors. Use all donors and
   flag nonpositive in-plane forces or negative inferred amplitudes.
3. Predict the vertical moment as b_z + α (T_R − b_R) where b
   denotes the Newtonian baryons and T the stellar kinetic moments.
   No target dark forces, vertical velocities as a response variable
   or QUMOND fields enter the donor selection. T_R itself includes
   the mixed velocity moment from the original 3D estimator. Predict
   QUMOND directly as b_z + p_z. A separate diagnostic compares
   QUMOND with the donor halo normalized to the QUMOND in-plane
   force, using the signal p_z − α p_R from the previous test.
4. Score against T_z only after constructing predictions. Report
   absolute errors relative to the native total vertical moment for
   comparison with the earlier results. Also compare the two
   absolute errors directly, without any native normalization.
   Count 2|T_z − prediction| < |p_z − α p_R| and whether the
   conclusion holds for every one of the seven donors. Compare
   equal-weight host medians and the Core subset. Explain any
   disagreement between the half-gap test and the direct comparison.
   Quantify the roles of stellar recovery and missing halo geometry
   using the native gravitational moments only during scoring.

The seven donors do not sample the full distribution of halo shapes.
Independently scaling a field in each window imposes no global
equilibrium. The tracer evolved in Newtonian gravity. These tests
set conditions for the zoom comparison and cannot select a cosmology.
