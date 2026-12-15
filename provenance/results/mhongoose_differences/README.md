# Radial changes in the difference between opposite rays

The [previous selection](../mhongoose_centres/README.md) failed the
original matched-acceleration test. Keep all previous decisions.
The present calculation is a separate exploratory analysis at the
same angular positions. No observed velocities enter. The acceleration
curvature at nominal mass and 250 pc has already been evaluated. A
new statistic applied to the same sample cannot provide confirmation.

Use NGC 7424, ESO 300-G014, and ESO 302-G014. Keep both fixed origins,
radio maps r00_t00 and r10_t00, stellar M/L 0.5 and 0.7, and 250 and
125 pc force grids in the 64 kpc periodic box. Recompute the two
Poisson solutions for QUMOND at each mass. Save forces along 11
opposing pairs and at the gas emitters. Retain the original gas and
stellar images, scale heights, and beam parameters.

At each radius take the mean of the 11 differences in inward radial
acceleration, positive major axis first. For each original triplet use
the outer value minus the inner value and the middle value minus
linear interpolation in log radius. Subtracting any spatially uniform
acceleration adds a constant to each ray difference and cancels from
both statistics. A centred spherical halo also cancels. Verify both
identities directly. Compare with an empirical local RAR control where
the inward baryonic field permits the calculation.

For projections use the sum of signed line-of-sight velocities on
opposite sides, followed by the same two radial contrasts. An unknown
systemic velocity cancels. A constant acceleration need not cancel
after conversion to speed. Check both raw and origin-subtracted forces.
Use the measured H I tracer locations and positive redistributed
weights with each map's Gaussian restoring beam. Report missing or
nonpositive circular solutions. Retain every preselected position.
Use the nominal NFW model and the existing NFW and DC14 halo grid.
Evaluate model ranges over independent nuisance choices in addition
to differences at fixed inputs. A strict separation requires disjoint
ranges with all required cases valid. Compare the two spatial origins
separately and jointly. Do not open observed velocities or transfer
a successful selection from a subset to the full family.

## Projected comparisons

Use a circular velocity proxy sqrt(R g) at each detected gas position
with the fixed inclination and major axis. The input maps already
contain the response of the radio beam. Smooth each with the Gaussian
beam of the other reduction so both tracer maps have the same nominal
final covariance. Transform each beam from east and north to the disc
plane and truncate the additional kernel at five Gaussian widths.
The calculation approximates the tracer with redistributed positive
H I mass. No deconvolution, pressure correction, molecular gas,
streaming, or measured velocity enters. Report the direct predictions
along rays separately. A symmetric control has circular speed
80 R / sqrt(R² + 4) km/s for R in kpc. A nonzero contrast from the
control measures the influence of asymmetric emission and smoothing.

For a unit rms error in each measured centroid, assume the Gaussian
overlap correlation of the common beam. Propagate the full covariance
including shared rings and angular positions. Half the independent
model gap divided by the unit noise response gives the centroid rms
for a one standard deviation displacement to the midpoint. The scale
is conditional on the covariance and gives no observed significance.

All 11 pairs must have positive tracer support on the three rings of
a triplet, including the middle ring for the endpoint statistic. For
projected contrasts reject any aperture receiving positive weight from
an emitter without a positive inward force. For the halo sensitivity
vary stellar offsets by 0 and ±0.15 dex and concentration offsets by
0 and ±0.11 dex. Mark DC14 cases beyond the calibrated stellar fraction
and exclude only the uncalibrated predictions from the comparison.
Test both signs of the separation and report the full search.

## Combined contrasts

Select common support and weights on the 250 pc mesh. Replay the same
apertures, weights, and threshold on the 125 pc mesh without refitting.
Treat loss of a required sample as missing. Compare steps alone, bends
alone, and the union. Pivoted QR removes linearly dependent contrasts.
Maximize the worst gap over independent baryonic choices with the
absolute weights on all individual line-of-sight centroids summing
to at most one. Use the fixed published direction of the receding side.
Report one score against nominal NFW, one against the halo family, and
one against all halo models plus the empirical local RAR and symmetric
velocity control. Propagate a common Gaussian beam covariance for each
nonzero score. The transfer between force meshes tests numerical
stability on the same data. Statistical validation requires independent
realizations and physical systematics beyond the tested model family.
