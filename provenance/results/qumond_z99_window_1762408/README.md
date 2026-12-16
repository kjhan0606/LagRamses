# Initial transfer sensitivity on the Group 434 Lagrangian scale

We used the three [baryon-only GR tables at redshift 99](../qumond_z99_initial_1758428/README.md). The parent cube has side length 25 comoving Mpc/h. We count all signed modes on the corresponding level 12 lattice using a convolution of the integer squared-frequency counts. The fundamental mode is 2π/25 in h/Mpc. The corner reaches 891.52 h/Mpc. We interpolate the signed tables in log wavenumber. We weight density variance by the discrete multiplicity and k to the power n_s = 0.965. The linear peculiar velocity and the Newtonian acceleration gain an additional k⁻² in variance. Common factors such as the background expansion and the Poisson coefficient cancel between transfer tables.

We use spherical top-hat smoothing at 0.6673, 0.10 and 0.025 comoving Mpc/h and retain an unsmoothed comparison. The largest radius encloses the Group 434 mass of 1.6151 × 10¹¹ solar masses at the mean density of the original ΛCDM parent. It is a scale for the comparison. The same patch can evolve differently in the baryon-only model.

| Window | Field | Relative RMS change with table sampling | Relative RMS change with integration settings |
| --- | --- | --- | --- |
| Group 434 radius | Density | 1.04 × 10⁻⁴ | 2.17 × 10⁻⁹ |
| Group 434 radius | Peculiar speed | 2.04 × 10⁻⁵ | 1.09 × 10⁻⁹ |
| Group 434 radius | Newtonian acceleration | 1.74 × 10⁻⁵ | 1.27 × 10⁻⁹ |
| Unsmoothed | Density | 1.21 × 10⁻⁴ | 8.99 × 10⁻⁹ |
| Unsmoothed | Peculiar speed | 2.27 × 10⁻⁵ | 1.10 × 10⁻⁹ |
| Unsmoothed | Newtonian acceleration | 1.93 × 10⁻⁵ | 1.28 × 10⁻⁹ |

The numerator is the RMS of the difference between two interpolated transfers and the denominator is the RMS from the denser table for the sampling comparison, or from the tighter table for the integration comparison. The integration comparison changes both the tolerance and the minimum initial integrator step. The [window table](windows.csv) records all 24 comparisons and the fractional variance lost at each upper wavenumber cut. Above 445.76 h/Mpc the band holds less than 3.84 × 10⁻¹⁶ of the unsmoothed density variance and 1.86 × 10⁻²¹ of the unsmoothed peculiar velocity variance in both reference tables. Several high-frequency band norms differ substantially when each band is normalized separately. The integrated comparison limits the role of those bands in the linear initial variance under the specified model assumptions.

The Newtonian acceleration is a linear proxy. Estimating the later nonlinear QUMOND acceleration and verifying phase registration in nested GRAFIC data require a spatial calculation. For a diagnostic seed run, the small missing variance at a restricted common maximum wavenumber supports testing the same retained modes on both meshes. Preserve a repeat that changes the cutoff before interpreting collapse or rotation curves.

The first job, 1762400, computed the same table but overwrote a copied CAMB input manifest with a manifest of the new analysis. The corrected runner stages the archive in a parent directory. The verified job reproduces windows.csv byte for byte and checks both manifests. Neither job generated initial conditions or simulation snapshots. The analysis uses only the archived transfer table and simple lattice and spherical window weights.
