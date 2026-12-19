# Stellar mass deposition in the NGC 2403 force calculation

Grammar 1791475 used d506c4c2. In the table the columns give the
decrease in the QUMOND minus NFW contrast compared with deposition
at zero width on the same force mesh. All entries are percentages.
Each width is the side of the cube used to spread the stellar mass.

| Stellar M/L | Force mesh (pc) | 70.79 pc | 141.58 pc | 283.16 pc |
|---|---:|---:|---:|---:|
| 0.5 | 125 | 0.87 | 2.96 | 11.13 |
| 0.5 | 62.5 | 1.30 | 4.40 | 14.85 |
| 0.7 | 125 | 1.22 | 3.83 | 14.29 |
| 0.7 | 62.5 | 1.98 | 6.29 | 20.91 |

For the finer mesh, the unsmoothed contrasts differ by 0.003178 dex
at M/L = 0.5 and 0.001313 dex at M/L = 0.7. Spreading the stellar
mass over a 283.16 pc cube changes the QUMOND speed by at most
0.669 and 0.778 km/s over all 64 rings. Even small speed changes
matter for a statistic formed by subtracting two similar profiles.
The fractional effect depends on the force mesh, especially when the
denominator is small. These two resolutions do not prove convergence.

Grammar 1791484 uses d6878dd9 to repeat all eight measurements on a
31.25 pc grid. Its results are separate. The columns in curves.csv
are speeds in km/s. Run `sha256sum --strict -c artifacts.sha256` to
verify this archive.

## Method

At the present epoch, one cell at levels 19, 20 and 21 spans 283.16,
141.58 and 70.79 pc in the 100 Mpc/h zoom. A two-cell cloud on L22
also spans 70.79 pc. The source calculation uses these widths and an
unsmoothed control in a 64 kpc periodic box. The stellar model is
separable in the vertical and in-plane coordinates. We integrate the
exponential height profile in each cell and sample the radial profile
at the in-plane cell centre. We first discretize the stars on a
15.625 pc mesh in every case. We convolve along each axis with a
normalized box, including the exact overlap between piecewise constant
source and receiving cells. Reflection at the symmetry and periodic
planes conserves the mass. Block averages transfer the result to each
force mesh. Gas is unchanged for a given force mesh.

We solve the Newtonian and QUMOND field equations on the same periodic
mesh and use the median inward acceleration from 64 directions per ring.
We add the same photometrically assigned NFW halo in quadrature to the
Newtonian baryon speed for each width at a given stellar M/L. For each
model we subtract a linear interpolation in log radius between 1.77
and 2.57 kpc from log acceleration at 2.18 kpc. The gap is this contrast
in QUMOND minus that in the baryon-plus-NFW model.

The zero-width control uses the same oversampled stellar surface density
as the filtered models. A separate call with the legacy input sampling
reproduces all 64 archived Newtonian and QUMOND speeds for both mass
normalizations on the 125 pc mesh. We test the deposition of the
gravitating source alone. This experiment omits particle sampling noise,
particle interpolation of the field, adaptive mesh boundaries, feedback,
disc evolution and the observational beam.
