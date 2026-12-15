# Stellar mass and force resolution in NGC 7793

The same six pairs of bends pass the 0.05 dex cut on all four meshes. In the original 64 kpc cube with 512 cells per side, the two earlier estimates of the stellar mass for halo assignment give an upper estimate of about 1.11 per cent for the retained squared distance with independent errors. Using the disc mass to assign the halo raises the upper estimate to about 1.39 per cent at the same resolution. The new estimates over all four grids stay below 1.51 per cent for independent errors and 8.48 per cent for a 1 kpc exponential correlation length. The absolute fraction changes with resolution. A small retained fraction persists across the four grids.

## Fixed inputs

The [code](rar_p1_stellar.py) reads the original 12 radii, their speed errors, and the six contrast rows from [the pilot calculation](../rar_ring_projection_1759026/). We test the original pairs without selecting new ones. We retain the same SPARC stellar surface brightness at a mass-to-light ratio of 0.50. The atomic gas comes from the naturally weighted THINGS map. The [annular measurement](extract_annuli.py) and [source preparation](prepare_source.py) record the map geometry, blank pixels, conversion and taper. The two earlier scripts use paths on the original cluster. The archived radial tables suffice to reproduce the field calculation.

[The original halo assignments](../ngc7793_photometric_halo_20261203/) use the THINGS Kroupa mass-to-light ratio on the SPARC luminosity and the PHANGS mass at the adopted distance. The two additional stellar masses follow from the integral of the prescribed piecewise linear stellar surface density and the catalogue luminosity multiplied by 0.50. We pass the masses directly to the inverse relation without a further initial mass function correction. The integral gives 3.503 billion solar masses and the catalogue gives 3.525 billion. The [calibration file](calibration.json) distinguishes the mass assigned to the halo relation from the small change in discretised stellar mass on each grid. Only the halo changes between calibrations on a given mesh.

## Results

We solved both periodic field equations with reflection symmetry and sampled the median inward acceleration at 64 azimuths. The maximum relative discrepancy with the compiled fields at the selected radii was below 2.4e-14 on the two common grids. Agreement verifies the same discrete operator. The calculation places no bound on deviations from an isolated boundary. The largest absolute offset between paired log baryonic accelerations was 0.04758 dex or less.

| Box in kpc | Cells per side | Cell width in pc | Independent | Exponential |
|---:|---:|---:|---:|---:|
| 64 | 256 | 250 | 1.01 | 5.46 |
| 64 | 512 | 125 | 1.40 | 7.71 |
| 64 | 1024 | 62.5 | 1.51 | 8.48 |
| 128 | 1024 | 125 | 1.39 | 7.69 |

The last two columns give upper estimates in per cent, rounded upwards, for the larger of the two new calibration results. The per-grid [table](sensitivity.csv) gives all 32 results. The 1024 rows of [the summary](summary.json) pool both box sizes. At the original calibration and resolution a projection onto the orthogonal polynomial and bend components gives a slightly different numerical enclosure from the earlier bound. Both methods recover the same sampled maxima. Each halo cell spans a common mass and concentration for all contrasts. The numerical checks compare the projected fractions on the sampled grid with a separate covariance pseudoinverse. Over all calibrations and grids the slope accounts for at least 96.5 per cent of squared shape distance for independent errors. Using the least favourable correlations separately for each contrast gives an endpoint separation above 0.453 and a maximum separation below 0.104 after removing a quadratic. The calculation tests model separation. None of the alternative settings add a galaxy or establish a preference from its observed speeds.

## Reproduction

Grammar job 1760923 ran on four CPU cores in 51 seconds at revision 47f32f0bcfb7b390c40d0c4e1c641f66c8eb4f16. Peak memory was 2486412 KiB. The calculation used archived force tables and wrote no snapshots. It required no raw velocity cubes. Use `sha256sum -c archive.sha256` for this directory. Copy all files listed in inputs.sha256 to a fresh directory on a compute node and run `python3 -B rar_p1_stellar.py` with NumPy, SciPy and Matplotlib. Use one BLAS thread and four CPU cores. The tabulated fields, halo calibrations and the two estimates of stellar scale height can be checked in profiles.json and calibration.json.
