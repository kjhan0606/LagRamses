# What precision can separate the predicted radial forces?

A spherical halo of positive, strictly decreasing density can reproduce the QUMOND force proxy at every sampled outer radius of DDO 47 and DDO 133. A separate analytic halo exists for each of 72 tabulated field profiles. The profiles describe two galaxies, not 72 independent observations. We do not fit measured rotation speeds. No result here gives a halo abundance, an equilibrium distribution function or a cosmological model ranking.

## Selection and scope

We use all [DDO 47 fields](../ddo47_outer_1756508/README.md) and [DDO 133 fields](../ddo133_field_1753130/README.md). Both calculations used the same baryons for Newtonian gravity and QUMOND with the simple interpolation function and no imposed external field. We compare azimuthal means of inward radial acceleration separately for each model. The speed proxy is the square root of the mean inward acceleration times radius. The projected proxy multiplies this speed by sin i. A physical H I velocity estimator also depends on pressure, noncircular motions, sampling, beam and projection. These idealized proxies are not observed gas velocities.

* DDO 47 uses natural and robust H I reductions at 30, 37.4 and 55 degrees. The 32 kpc box has 125 pc cells at V-band M/L 0.5, 1 and 2, or 62.5 pc cells at M/L 1. We use the seven radii from 120 to 210 arcsec in 15 arcsec increments and separately the five from 150 to 210 arcsec. The latter have a buffer from the flagged inner region. The common beam of 18 arcsec exceeds the angular sampling step.
* DDO 133 uses natural and robust H I maps, two light profiles at 3.6 micron M/L 0.5, two position angles and the Iorio and photometric centres. The inclination is 38.9 degrees. The fine and base grids cover 32 kpc at 62.5 and 125 pc. The wide grid covers 64 kpc at 125 pc. Ten sampled radii run from 66 to 165 arcsec in 11 arcsec increments. The outer six start at 110 arcsec beyond the adopted bar extent. Bar gravity and induced flows can persist there. See [the original radial limits](../ddo133_baryons_1674140/README.md).
* The four [NGC 2403 cases](../rar_convex_pair_1760388/README.md) use a distinct noise convention. We take the quoted SPARC errors on deprojected speeds as the unit noise vector. They do not enter the two-dwarf forecast.

The DDO 47 labels broad and outer here correspond to outer and buffered in the original templates. Fitting and forecasting use no resolved target velocities. The programme had prior access to published global properties and pilot measurements. These two development targets cannot establish a discovery in a new validation sample.

## Exact results for ordered densities

Write m_i = R_i² (g_Q − g_bar), with G absorbed, x_i = R_i³ and m_0 = x_0 = 0. Construct the successive slopes d_i = Δm_i / Δx_i and append d_(n+1) = 0. A density exists with strictly positive, strictly decreasing shell means exactly when every c_i = d_i − d_(i+1) is positive. Each c_i is linear in the sampled masses. The signed margin column gives the minimum c_i divided by the sum of absolute contributions to that c_i. At a positive margin this is the smallest relative change, in the maximum norm on individual enclosed masses, permitting any slope inequality to reach equality. The margins concern the tabulated profiles. They do not bound solver errors.

For a scale a choose K_p(r,a) = r³ [1+(r/a)^p]^(−3/p) at positive even p. A halo with G M(r) = Σ c_j(p) K_p(r,R_j) has 4πGρ = 3 Σ c_j(p) [1+(r/R_j)^p]^(−1−3/p). The square matrix of kernels tends to min(x_i,x_j). Its determinant tends to the product of Δx_i. The solution therefore tends to the positive coefficients above and stays positive for sufficiently large finite p. This constructs a finite-mass halo with analytic, strictly decreasing density for r>0. A strictly decreasing continuous density also implies the strict shell inequalities. Large p can give sharp changes across narrow intervals. Smoothness does not imply slow variation.

[Grammar 1760465](job.sbatch) used exact rational differences of the original decimal accelerations. For DDO 133 it checked the centre-subtracted means against the [first calculation](power/job.sbatch) using the original frame. The algorithm also solved the interpolation equations for successive powers of two and integrated each positive example independently. The [coefficients](smooth.json) give numerical examples. The [shell signs](strict.csv) and continuity argument establish existence. The maximum fractional mass error from quadrature was below 9 × 10⁻¹⁶. A smaller p or a different set of scales might work.

| Galaxy | Grid | Matched over wider range | Matched over outer range | Positive margin over outer range |
| --- | --- | --- | --- | --- |
| DDO 47 | base | 7/18 | 18/18 | 0.00125 to 0.00459 |
| DDO 47 | fine | 1/6 | 6/6 | 0.00199 to 0.00481 |
| DDO 133 | base | 8/16 | 16/16 | 0.00249 to 0.00596 |
| DDO 133 | fine | 8/16 | 16/16 | 0.00182 to 0.00601 |
| DDO 133 | wide | 8/16 | 16/16 | 0.00249 to 0.00595 |

At the finer spacing, every wider DDO 133 test about the Iorio centre allows exact interpolation. Every corresponding test about the photometric centre fails. For DDO 47 only the natural reduction at 37.4 degrees allows an exact match over all seven rings at the finer spacing. These differences do not identify the true centre, map or law. If a fixed halo and QUMOND produce identical means and the same noise law, no statistic of those means with that noise can discriminate them. An arbitrarily precise measurement of the same finite set of means cannot remove this degeneracy.

## Forecast for a more restricted density

[Grammar 1760448](power/job.sbatch) minimizes D² = Σ (V_i − Q_i)² / s_i², where V_i² = b_i + H_i, Q is the QUMOND speed, b the squared baryonic speed, H the squared halo speed, and s the unit noise vector. For the dwarf calculations we store intrinsic speeds in km/s and set s_i = 1/sin i for noise of 1 km/s on projected speeds. Distances can equivalently be read as norms in projected km/s divided by the unit noise. We compare a nominal NFW assignment, all nonincreasing spherical densities and the subset convex in squared radius. The last class uses the [positive kernel representation](../rar_convex_pair_1760388/README.md).

The objective is convex in H. Positive coefficients supply a feasible upper bound. For w_i s_i² < 1, completing the square gives

    (sqrt(x) − Q_i)² / s_i² ≥ w_i x − w_i Q_i² / (1 − w_i s_i²).

Require Σ w_i H_i ≥ 0 for every allowed halo. Summing the above inequality at x = b_i + H_i supplies a lower bound. For uniform spheres the weighted kernel is linear between knots in cubed scale. For densities convex in squared radius the minimum over continuous scales follows from the endpoints and stationary points. The [audit](provenance/tools/rar_vpower.py) uses fractions for each dual test and each constructive upper bound including the rounded square roots. Each distance bracket has width below 10⁻⁵. The [profiles and weights](fits.json) and [precision table](precision.csv) cover all 148 cases. Fields, meshes and assumptions remain outside the numerical optimization bounds.

For Gaussian errors with fixed independent standard deviations σ s_i, a test rejecting any halo with probability at most 0.05 cannot have power against QUMOND greater than Φ(D/σ − Φ⁻¹(0.95)). This follows by requiring size control even for a single closest halo. The most powerful test of that simple pair thresholds the projection along the standardized mean difference. For 90% power the required σ is at most D divided by Φ⁻¹(0.95) + Φ⁻¹(0.90). This necessary condition does not guarantee that a test exists at that precision. The separate accuracy column assumes equal priors for that single pair.

Combine one fine-grid DDO 47 model and one fine-grid DDO 133 model, using a separate halo for each galaxy and independent errors. There are 96 alternative pairs, not 96 measurements. For densities convex in squared radius the joint upper bounds at 1 km/s range from 5.29 to 11.40 per cent on the outer rings and from 7.78 to 34.48 per cent on the wider sets. Even the most favourable wider case needs σ below 0.426 km/s for 90 per cent power. Across the full set a common precision would have to reach 0.077 km/s or better. These are illustrative Gaussian bounds conditional on the reported fields. They do not propagate the actual cube covariance or set a universal observational limit.

## Decision and reproduction

Keep the measured velocities masked. The outer mean forces cannot support an exclusion of unrestricted decreasing spherical haloes. The wider selection depends on centre and gas weighting, and includes radii at risk of noncircular flows. Before any independent test, require a physical constraint on the halo profile or an extra observable with a different dependence on the gravitational field. Preserve the original exclusions and calibrate any new statistic using model cubes.

Verify sha256sum -c inputs.sha256 artifacts.sha256 here and under power/. Run the two archived Python scripts rar_vpower.py and rar_vstrict.py under provenance/tools in that order from a fresh output directory on a compute node with NumPy and SciPy. Keep assertions enabled. [Accounting](accounting.txt) covers both jobs. Neither job produced a simulation snapshot.

## Review and next measurement

Astra 6.3 checked the interpolation argument and the conditional Gaussian bound on 16 December 2026. This was a theoretical review without a separate numerical replay. A spherical halo has identically zero R Δg_z − z Δg_R at a common position, where the excess is measured from the Newtonian field of the baryons. Test the excess away from the plane against flattened halo alternatives. The [earlier vertical calculation](../ngc2403_vertical_1751167/README.md) compares two points at equal spherical radius. The [oblate fits](../ngc2403_oblate_1751257/README.md) show the importance of bounding flattening and stellar mass independently. No measured vertical acceleration has been used. Neither the analytic construction nor a velocity forecast justifies opening the two kinematic profiles.
