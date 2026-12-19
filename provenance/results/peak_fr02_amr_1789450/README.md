# NGC 2403 on the native composite mesh

The innermost measured speed is 76.6 ± 1.12 km/s at 1.06 kpc. Increasing
the stellar mass-to-light ratio from 0.5 to 0.7 raises the QUMOND speed
from 67.48 to 76.82 km/s there. At 2.57 kpc the observed speed is
98.2 ± 1.41 km/s and the same change raises the prediction from 98.70
to 111.66 km/s. A constant increase in stellar mass improves the central
point but worsens the fit across the 16 inner radii.

[Rotation curves and acceleration residuals](peak_fr02_inner_1789464/inner.pdf)
and [all speeds and accelerations](peak_fr02_inner_1789464/inner.csv).
The panels use the 31.25 pc mesh. The lower panels show twice the
decimal logarithm of the observed to predicted speed ratio. Error bars
propagate only the quoted speed errors to first order.

| Disc M/L | Baryons alone | QUMOND | Baryons + NFW |
|---:|---:|---:|---:|
| 0.5 | 24.21 | 6.71 | 12.19 |
| 0.7 | 12.01 | 8.23 | 3.38 |

Entries are unweighted rms speed residuals in km/s from 1.06 to 2.57 kpc.
These numbers depend on the assumed stellar mass. They do not measure
the odds for either gravity model. The pilot uses the same
[photometrically prescribed NFW halo](../ngc2403_external_halo_1324385/)
throughout. The baryon-only Newtonian result isolates the disc contribution.
The comparison has no live halo, galaxy formation, or time evolution.

## Local acceleration contrast

At 2.18 kpc we subtract the line joining 1.77 and 2.57 kpc in log radius
and log acceleration. The table gives the QUMOND contrast minus the
baryon-plus-NFW contrast in dex using native gradients and 64 azimuths.

| Disc M/L | 125 pc | 62.5 pc | 31.25 pc | Uniform 31.25 pc |
|---:|---:|---:|---:|---:|
| 0.5 | 0.002923 | 0.003189 | 0.003301 | 0.003319 |
| 0.7 | 0.001194 | 0.001335 | 0.001401 | 0.001415 |

[Local contrast figure](peak_fr02_summary_1789450/ngc2403_amr.pdf) and
[all variants](peak_fr02_summary_1789450/contrast.csv).
The observed contrast is 0.01962 ± 0.02003 dex for independent ring
errors. At 31.25 pc the gap is 0.165 or 0.070 times this uncertainty.
Across the [three assumed covariance models](../peak_disc_error_1781493/)
it stays below 0.213 times the corresponding uncertainty. The triplet
was selected in a pilot analysis. It cannot provide an independent
test of the models.

## Numerical scope

Grammar jobs 1789408 and 1789409 measured 125 and 62.5 pc. Jobs
1789416 and 1789417 measured 31.25 pc. Jobs 1789442 and 1789443 moved
the in-plane edges of the finest square at 62.5 pc from ±3.25 kpc
to ±2.75 and ±4.00 kpc at fixed vertical extent. Among those
three placements the gap spans at most 0.000047 dex. The maximum
QUMOND speed change across all 16 radii is 0.042 km/s for that
boundary test and 0.128 km/s for the last spacing change. The latter
also changes the spatial extent of the finest level. These changes
give empirical sensitivity estimates. They do not bound the absolute
error or test a ring crossing a refinement boundary.

Both Poisson solves used the [GMRES(200) test runtime](../peak_disc_force_1775299/)
with the FFT preconditioner. The production default is GMRES(40).
All relative residuals were below 1e-9. The nonlinear QUMOND source
uses the Newtonian field and zero imposed external field. We average the
two planes adjacent to the midplane, interpolate the Cartesian gradients
and take the median radial projection around each ring. A separate check
uses fourth-order differences of the same potentials. Switching to that
gradient or sampling 1024 azimuths changes the finest gap by less than
0.000028 dex.

We preserve the [64 kpc periodic box and radial profiles](../peak_disc_spacing_1781435/).
The gas profile comes from the digitized FR02 figure and may differ from
the SPARC mass model. For AMR we average the 2048 by 2048 surface density
samples over coarser cells and integrate the vertical exponentials.
Both mass integrals agree with their expected values to relative tolerance
1e-10. The uniform calculations sample the radial profiles at each mesh
spacing. The solvers, gradient estimators and mass discretizations all
contribute to the AMR versus uniform differences.

## Reproduction

The field runner uses e723cd7b for the spacing tests and 1a35a637 for
the edge tests. The source and plane digests under each measurement
directory refer to the original runs in /gpfs/kjhan/RAR_QUMOND/analysis.
The inner calculation reads those planes. The two archived analysis
directories can each be checked with
`sha256sum --strict -c inputs.sha256 artifacts.sha256`.
Speed and contrast vectors in the JSON reports follow the column order
of the rms table. No simulation snapshots or backups were produced.
