# Blind rotation-curve predictions for the NGC 5088 candidate

Grammar 1790220 completed 18 conditional calculations at revision
1ca78a58. The candidate remains on hold. We read no rotation velocities.
The [H I diameter](../rar_p2_s4g5088_1789637/) depends on the orientation
and smoothing, and [the two sides](../rar_p2_s4g_sides_1789836/) differ
substantially in integrated intensity. These are exploratory forecasts.

## Result

At ring 3 (30.03 arcsec), all 18 median differences in local log
acceleration are negative. The medians range from -0.00825 to -0.00579 dex.
For the reference S4G orientation with strong gas smoothing we obtain

| Stellar M/L | Median gap (dex) | 16th to 84th percentiles | Speed error for unit signal to noise (km/s) |
|---|---:|---:|---:|
| 0.5 | -0.00803 | -0.01046 to -0.00618 | 0.823 |
| 0.7 | -0.00651 | -0.00840 to -0.00518 | 0.748 |

At M/L 0.5, halving the box changes the median to -0.00773 dex.
Halving the cell size at that smaller box gives -0.00810 dex.
The median error needed for unit signal to noise ranges from 0.653
to 0.845 km/s across all cases. The innermost contrast at ring 2
changes sign when the stellar bins double in width. We highlight
ring 3 after inspecting the predictions. This is not a prespecified
detection statistic. A broad change in the slope can produce curvature
even without an individual gas feature.

## Inputs and calculation

* The S4G P3 fixed ellipse provides corrected cumulative AB magnitudes
  at 3.6 microns. Interpolate flux in aperture area, difference at annular
  edges, and divide by face-on area in the optically thin disc approximation.
  The code uses 3631 Jy for AB zero and a solar magnitude of 3.24 Vega
  with zero point 280.9 Jy. Both sets of bins conserve the enclosed light
  before mesh sampling. Keep this stellar profile fixed across gas geometries.
* Refit the H I integrated map with channel counts. Reproduce the two
  S4G profiles and use nominal smoothing for the outer optical g and z
  ellipses. The latter change gas centre, position angle and inclination
  together. Include helium via 1.36 times H I. Omit molecular gas.
* Each beam spans 12.0125 arcsec. The reference uses 20 stellar annuli
  inside ten beams and exponential heights of 0.2 and 0.1 beams for stars
  and gas. Taper the stars and gas linearly over one beam starting at ten
  and twelve beams, respectively. The gas cutoff is a model choice.
  The short case starts the gas taper at ten. The thick case doubles
  both heights. The rebin case uses ten stellar annuli.
* Solve the periodic 3D Newtonian and QUMOND equations on a uniform
  mesh with reflection symmetry. The reference spans 64 beams at eight
  cells per beam. The small and fine boxes span 32 beams with eight and
  sixteen cells per beam. These checks use the strong S4G gas fit.
  The solver uses the simple interpolation function with a0 = 1.2e-10
  m/s². Box dependence matters for the outskirts. No isolated boundary,
  external field, AMR evolution or live halo was tested.
* Pair 4096 draws across alternatives. Use the systemic redshift with a
  CMB correction and 300 km/s peculiar motion dispersion, without a group
  constraint. Use the catalogue total magnitude 12.550 for stellar mass
  with distance scaling under the low-redshift Euclidean approximation.
  The existing WALLABY halo prior uses the archived mass function,
  0.15 dex scatter in stellar mass and 0.11 dex in concentration.
  Add the spherical NFW dark component to the same Newtonian disc.
  This comparison cannot establish a prediction from cosmological hydro.

## Tables

The stars and hi tables give mass surface densities in solar masses
per square parsec. The fields table gives inward accelerations in SI.
The speeds table gives intrinsic circular speeds and paired QUMOND
minus disc-plus-halo differences in km/s. No line-of-sight projection
or beam convolution of model velocities was applied.

In local.csv, subtract the straight line through the two adjacent points
in log10 radius and log10 acceleration from the central value. Columns
cq and cn give this contrast for QUMOND and disc plus halo. The gap is
cq minus cn. We propagate equal independent speed errors to first order
under each model and use the larger uncertainty. Adjacent triplets share
rings. Percentiles summarize the conditional draws, excluding observational
systematics. They give no observed significance.

The shape columns of summary.csv give the Euclidean norm in km/s of
the speed difference after removing a quadratic in radius from rings
1–10 or 3–10. They are neither RMS errors nor measured significances.
Both checksum manifests passed on GPFS. The artifact manifest passes
in this archive. Input maps and photometry remain in the job directory.
