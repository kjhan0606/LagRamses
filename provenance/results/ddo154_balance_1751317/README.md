# DDO 154 rotation, line width, and vertical gravity

Grammar 1751317 completed on grammar031 in 14 s with one CPU.
The job used [the replay script](job.sbatch) at revision
e4d18d62b193ca4d18c0e2b5293c33c14e1aca6e. No new force solves,
snapshots, or backups were required.

## Provenance

1. Grammar 1751249 at 4a82e3c92a90065aa912455a22ec1b55e984fc6e
   finished eight field calculations and wrote [vertical.json](inputs/vertical.json).
   The job failed during the subsequent fit to the measured speeds
   and widths. The common numerical correction to all dual weights
   left an excessive gap between bounds. See [parent.err](parent.err).
2. Grammar 1751305 at 16d04599c67a521361ada003ce0b774a889f9909
   separated the two corrections and replayed the spherical fits.
   A fixed-profile check then failed with reconstructed radial knots.
   See [first_replay.err](first_replay.err).
3. Grammar 1751317 verified the parent input manifest and the saved
   columns against pinned hashes. The replay restored the original
   knots and window widths for the fixed models. All 72 combinations
   of grid, height, model, and variance prescription reproduced the
   archived status and minimum to relative tolerance 1e−9 and absolute
   tolerance 1e−8. The spherical fits passed independent checks of the
   saved coefficients and lower bounds in physical units.

Both manifests passed in the run directory. Run `sha256sum -c results.sha256`
here to verify both JSON files. The input manifest also covers staged
source files and observational tables in the original run directory.
The [summary](summary.csv) transcribes the fixed minima from
settings[].balance.joint_support and the spherical bounds from
[observed_sphere.json](observed_sphere.json).

## Two different comparisons

At seven radii a separate nonnegative, nonincreasing spherical halo
for each grid and height matches the radial QUMOND excess to within
5e−13 km² s⁻². Including the vertical moment raises the minimum maximum
error to 57.88 to 65.55 km² s⁻² for a 0.20 kpc layer and 122.83 to
124.76 km² s⁻² for a 0.65 kpc layer. See settings[].joint_sphere.

The observational fit shares 21 rotation speeds and 21 apparent line
widths across 14 overlapping pressure windows at inclination 67.9°.
The table gives the minimum enlargement factor t for squared-speed
intervals with a free nonnegative in-plane to vertical variance ratio
at each radius. Each range spans four grids.

| Gas height (kpc) | QUMOND | SPARC NFW | Zhang NFW | Fitted spherical halo |
| ---: | ---: | ---: | ---: | ---: |
| 0.20 | 1.740 to 1.803 | 1.315 to 1.320 | 2.681 to 2.687 | 0.11185 to 0.11204 |
| 0.65 | 2.092 to 2.139 | 1.563 to 1.567 | 2.934 to 2.938 | 0.10871 to 0.10878 |

Only the fitted spherical family reaches t ≤ 1. Isotropy raises even
the fitted spherical minimum above 3.91. The fits assume a stationary
layer with no radial flow or vertical shear and use the tabulated
dispersion as a local line width. The free profiles need not describe
a smooth equilibrium galaxy. The dilation measures feasibility, carries
no significance level, and gives no likelihood ratio for cosmologies.
