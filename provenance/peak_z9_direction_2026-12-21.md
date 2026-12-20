# QUMOND directions and the radial change of the force ratio near redshift 9

We revisit the [two contraction sites](peak_z9_contraction_2026-12-21.md)
in the 100 comoving Mpc/h QUMOND parent 1795165. Ranks 2 and 4 passed
the earlier displacement and deletion tests. We keep all 56 original
density maxima, their coordinates and their original gas weights.
These positions are selected from one simulation. The apertures can
overlap. The parent cell spans about 58 physical kpc. This analysis
tests a calculation of peculiar gravity on infall scales.

## Two solvers and a fixed density

[Grammar 1799312](results/peak_z9_direction_1799312/summary.json)
followed the [plan](peak_z9_direction_plan_2026-12-21.md). The
unsmoothed finite-volume reference reproduced the three stored
components of acceleration to relative L2 error 1.31 × 10⁻¹⁴. It
also reproduced all 112 original comparisons of internal directions.

We replaced each cell mass by a periodic Gaussian of width σ = 1.5
or 2.5 parent cells. Within each choice we evaluated the same density
on two uniform meshes. Every original centre coincides with a finer
node. The maximum difference in density at these positions was below
4 × 10⁻¹⁶ of the peak value. No new initial modes or integration
steps enter the test. Each Gaussian redistributes the source mass.
The measurement weights and apertures always use the original cells.

The finite-volume code solves both discrete Poisson equations.
The Fourier calculation obtains the Newtonian vector field from
the density, applies the same simple interpolation function, then
projects the result along each wavevector. It sets the mean mode
to zero. We checked the normalization on an oblique plane wave,
the nonlinear answer in one dimension and the removal of a
divergence-free test field.
[Code](tools/peak_z9_direction.py) ·
[All 1,008 measurements](results/peak_z9_direction_1799312/measurements.csv)

## Direction after subtraction of the mean acceleration

After subtracting the mass-weighted mean of each vector field,
fit an independent signed scalar at every cell to minimize the
difference between QUMOND and the scaled Newtonian vector.
The residual measures the component perpendicular to the centred
Newtonian vector. We divide its mass-weighted rms by the rms of
the centred QUMOND field. A separate test applies the algebraic
interpolation to the full Newtonian acceleration before centring.
That residual includes errors in both magnitude and direction.

![Transverse fractions at the same sites](results/peak_z9_direction_plot_1799329/direction.png)

[Figure PDF](results/peak_z9_direction_plot_1799329/direction.pdf) ·
[Summary](results/peak_z9_direction_plot_1799329/summary.json) ·
[Solver differences](results/peak_z9_direction_plot_1799329/diagnostics.csv)

The horizontal coordinate always uses the 512³ Fourier solution.
The vertical coordinate compares the finite-volume solutions at
the same locations. The table gives medians over 56 centres.
The last column counts sites where the two methods agreed more
closely at 512³ than at 256³, comparing like resolutions.

| σ (cells) | Radius (cells) | Transverse, Fourier 512³ | Algebraic residual, Fourier 512³ | Absolute difference in transverse fraction at 512³ (percentage points) | Closer |
|---|---:|---:|---:|---:|---:|
| 1.5 | 2 | 7.19% | 10.55% | 0.50 | 40/56 |
| 1.5 | 4 | 6.65% | 10.22% | 0.56 | 45/56 |
| 2.5 | 2 | 8.36% | 9.99% | 0.27 | 46/56 |
| 2.5 | 4 | 8.28% | 10.63% | 0.31 | 55/56 |

The largest difference between methods on the finer grid was
5.88 percentage points. The median direction residual exceeds the
median discrepancy between methods. This comparison does not
establish convergence for every site or for the unsmoothed source.

## The radial trend depends on the source distribution

In a follow-up to the direction test, [Grammar 1799334](results/peak_z9_ratio_1799334/summary.json)
compared the ratio B of the inward acceleration in QUMOND to that in
Newtonian gravity from the same gas. For each force the inward
acceleration is the negative mass-weighted mean of the dot product
of centred position and centred force per unit mass, divided by the
rms radius. We computed log₁₀[B(4)/B(2)] in the two nested apertures.
This quantity compares the amplification at two scales. Its sign does
not give the direction of gravity.

![Change in the inward ratio across apertures](results/peak_z9_ratio_1799334/trend.png)

[Figure PDF](results/peak_z9_ratio_1799334/trend.pdf) ·
[Individual sites](results/peak_z9_ratio_1799334/ratios.csv)

Each point gives the original 256³ result on the horizontal axis
and the 512³ Fourier result for the smoothed source on the vertical
axis. Lines span the four combinations of solver and grid at that
smoothing width. Of 56 sites, 54 had positive inward projections
at both radii for both force laws in all nine calculations. We
used this intersection for all counts. The original field gave
a positive change at 46 sites and a negative change at eight.
Of the 46, **36 reversed sign in every smoothed calculation**.
No site changed in the opposite direction across all eight tests.

| Source | Increasing B | Decreasing B | Sign differs among calculations | Median log₁₀[B(4)/B(2)] |
|---|---:|---:|---:|---:|
| Original mesh | 46 | 8 | — | +0.0241 |
| σ = 1.5 cells | 8 | 44 | 2 | −0.0414 |
| σ = 2.5 cells | 6 | 48 | 0 | −0.0680 |

For the smoothed sources the counts require agreement across both
solvers and grids. The medians use the 512³ Fourier solutions.
Here are the two original sites of interest.

| Rank | Source | B(2) | B(4) |
|---|---|---:|---:|
| 2 | Original mesh | 1.831 | 2.087 |
| 2 | σ = 1.5 cells | 3.452 | 3.039 |
| 2 | σ = 2.5 cells | 4.507 | 3.760 |
| 4 | Original mesh | 2.080 | 2.228 |
| 4 | σ = 1.5 cells | 3.472 | 3.032 |
| 4 | σ = 2.5 cells | 4.386 | 3.716 |

The finite-volume calculation on the **same 256³ grid** also
reverses the sign at both sites for both widths. Consequently
a change of solver or grid is unnecessary to produce the reversal.
The widths are comparable to the inner aperture. They directly
alter the central concentration and the forces. They do not model
an observational beam applied to velocities. A radial trend from
these peaks should not become a prediction for galaxy rotation
curves without a separate check of the resolved mass distribution.
This test leaves hydrodynamic convergence, AMR boundaries and
the comparison with the matched ΛCDM parent open.
