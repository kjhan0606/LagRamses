# DDO 52 mass maps for the fixed-source gravity comparison

The last sampled rotation radius of DDO 52 is 5.393 kpc. The natural-weighted H I map places 21.26% of its signed atomic hydrogen mass outside that radius, and the robust-weighted map places 19.99% outside. Both extend to 11.37 kpc in the adopted disc plane. We retained the outer gas and its azimuthal structure in two alternative mass maps for lagRamses. They share the same stellar distribution. The preparation uses the published ring radii and geometry and does not read the rotation speeds. [Input maps and geometry](../rar_feature_sample_20261203/README.md) · [Stellar photometry](../ddo52_stellar_source_20261203/README.md)

| H I weighting | H I mass (10⁸ M☉) | Gas including helium (10⁸ M☉) | Fraction outside 5.393 kpc after gridding | Full-disc m = 2 amplitude, native → prepared |
| --- | ---: | ---: | ---: | ---: |
| Natural | 2.521 | 3.353 | 21.35% | 0.1045 → 0.1043 |
| Robust | 2.685 | 3.571 | 20.80% | 0.0937 → 0.0908 |

The two weightings use the same galaxy. We projected all nonzero pixels from each released masked moment-zero image into the fixed disc plane at 10.3 Mpc. The x-axis points along PA 6.5° east of north, the y-axis along PA 96.5° on the sky before deprojection by the cosine of the 55.1° inclination. Each native pixel contributes its signed H I mass to the four nearest map cell centres using bilinear weights. This conserves the signed mass and its first moments. We set negative deposited masses to zero and multiplied all remaining pixels by 0.99973 (natural) or 0.98734 (robust) to conserve the integrated H I flux. The gas surface densities include a factor of 1.33 for helium. Molecular gas, opacity corrections and emission outside the released masks remain unconstrained. [Source measurements and checksums](sources.json)

The complex coefficients in the annular table are the mass-weighted means of cos(mφ) and sin(mφ), with φ measured from +x towards +y. The table includes the central aperture, the 12 measured ring bins and the outer disc. Ring membership uses native or prepared pixel centres. The full-disc amplitudes are relatively stable, but the smallest aperture is sensitive to the 0.125 kpc gridding. Within 0.225 kpc the natural H I mass changes from 0.47 to 0.64 million M☉ between the two centre-based sums. At the adopted distance the natural restoring beam spans 0.59 × 0.36 kpc on the sky. Local force predictions require tests of both the source gridding and force resolution. [Annular masses and azimuthal coefficients](hi_structure.csv)

We distributed the stellar shell luminosities over the Cartesian mesh with 8 × 8 subpixels per map pixel, conserving the light in each input shell. The exponential continuation beyond 5.62 kpc extends to 16 kpc. This radial cutoff omits 24 M☉ from the extrapolated stellar disc for M/L = 0.5. Both maps contain 9.467 × 10⁷ M☉ in stars. The stellar distribution is axisymmetric and its photometric normalization remains uncertain. For a first vertical model we adopted exponential scale heights of 0.257 kpc for stars and 0.200 kpc for gas. The stellar value applies the project’s SPARC scale-height prescription to the 1.53 kpc inner light scale. Both heights are model assumptions. [Stellar shell photometry and normalization alternatives](../ddo52_stellar_source_20261203/README.md)

## lagRamses input and verification

Decompress one of the two files as `disc_map_code.dat` in each model run directory. The maps have 256 × 256 pixels covering 32 × 32 kpc in the midplane of a 64 kpc box with code length 1. The density unit is 10⁻²⁴ g cm⁻³. For `gravity_type=-6`, set `gravity_params(1:2)` to the stellar and gas exponential heights divided by 64 kpc (0.00400853585972409 and 0.003125). The file begins with `LAGRAMSES_DISC_MAP_V1` followed on the next line by the number of pixels on one side and the pixel width in code units. Subsequent rows contain stellar and gas surface density in code units, with x varying fastest. The density routine integrates each map pixel’s overlap with the simulation cell and the normalized exponential over its vertical extent. This source specifies baryons only. A ΛCDM prediction also needs independently constrained halo gravity. [Natural weighting](natural_disc_map_code.dat.gz) · [Robust weighting](robust_disc_map_code.dat.gz)

The compiled density callback reproduced the enclosed masses of all eight octants for each real input map. Tests with asymmetric synthetic pixels checked the coordinate order, cells crossing the edge, unequal scale heights and equality between a parent mass and the sum over its eight children. The regression also exercises malformed input and the existing radial source. These measurements cover the density operator. The DDO 52 Newtonian and QUMOND field solves, box and force convergence, noncircular kinematics and comparison to the observed rotation curve remain pending. The earlier DDO 154 executable predates the mapped source.

From the LagRamses checkout, regenerate the archives and their diagnostics into a new directory and test the production source callback with gfortran, NumPy, SciPy and Astropy installed.

~~~sh
python3 provenance/tools/ddo52_prepare_disc_map.py /home/kjhan/BackUP/rar/data/littlethings/ddo52 "$OUT"
python3 tests/test_rar_disc_map.py
~~~

The [Grammar Slurm build script](../../tools/rar_disc_map_build.sbatch) accepts the full Git revision containing the script and compiles a CPU FFTW/HDF5 executable in an isolated checkout under `/gpfs/kjhan/RAR_QUMOND/builds/disc_map_JOBID`. It requests one CPU, 32 GiB and two hours for compilation. It produces the executable, build log and checksums. A subsequent field run needs its own submission and effective namelist.
