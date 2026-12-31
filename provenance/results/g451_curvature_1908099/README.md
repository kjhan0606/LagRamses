# Predicting the first gas mass difference from the initial force

Grammar job 1908099 applied the [fixed prescription](plan.md) to the first [matched gas pair](../g451_fixed_n_1891724/). The initial gas, velocity, pressure and expansion history agree. We compare QUMOND with Newtonian gravity in a box containing baryons alone. Neither calculation had formed stars. This test isolates the response to gravity. The ΛCDM zoom has different matter and initial fields and does not enter this comparison.

The first attempt (1908088) stopped during unit validation. The nominal box width of 25 differs slightly from the value of 24.9999998359 Mpc/h in the output. The [analysis](g451_curvature.py) now reads the exact width from both headers and checks the original conversion against both info files. The two initial rms accelerations on the uniform grid agree with the corresponding [AMR norms](../g451_gravity_control_1802101/gravity.json) to within 4 parts in 100 million. This volume average places no bound on individual cells near refinement interfaces.

## Gas evolution without an imposed field

For a fixed comoving volume, define f as the fractional change in gas mass between redshifts 99 and 84.471 and y as the difference f_Q − f_N. The initial density and gravity give the quadratic term P in the difference. We used the model time interval of 11.57 Myr and no fitted coefficients. In G451, P is −1.22244 × 10⁻⁴ and y is −1.05337 × 10⁻⁴. The prediction overestimates the magnitude by 16.1%.

We compared the [same translated volumes](../g451_translation_1898963/) as in the earlier analysis. The tolerance applies separately to initial density contrast and specific net inflow. It is expressed in spatial standard deviations. The centred ratio is sd(P−y)/sd(y). The raw ratio is rms(P−y)/rms(y).

| Tolerance | Locations | Spatial correlation | Centred ratio | Raw ratio |
| --- | ---: | ---: | ---: | ---: |
| 0.01 | 56,771 | 0.999664 | 0.0626 | 0.1416 |
| 0.05 | 302,137 | 0.999629 | 0.0636 | 0.1417 |
| 0.10 | 612,014 | 0.999520 | 0.0659 | 0.1414 |

At 0.05 the mean error is −1.8312 × 10⁻⁵ and the rms error is 1.8401 × 10⁻⁵. Dividing the latter by sd(y) gives 0.648. Spatial deviations are much more predictable than the amplitude. All selected positions give y < 0. They overlap in a single realization. The quadratic expression follows from the same equations that evolve the gas. Agreement tests the early response and does not independently identify an external field. The [wavelength filter](../g451_growth_filter_1908048/) estimated the QUMOND signal from the evolved Newtonian calculation. Its published residuals have different denominators.

## Directional perturbation of the initial field

The static experiment holds the gas and the Newtonian tidal field fixed. The two trial axes are normal to the mean Newtonian acceleration b of the target. The first follows the projected stretching axis, the second is perpendicular to it. Each imposed Newtonian acceleration has magnitude |b| = 0.00094754 a₀. All four total mean fields have the same magnitude, 0.00134002 a₀. The applied amplitude is a chosen scale. We did not measure an exterior source of this strength.

We evaluated the quadratic term for both signs of both axes. D⁺ compares the two positive directions and D⁻ the two negative directions. The Newtonian relative field is identical in all four evaluations by construction and the arrays agree exactly. The table gives the predicted contrasts in units of 10⁻⁶ of initial gas mass. The first four rows use identical initial modes through |j| = 32 and project the response onto the same band at the same locations. The last row uses the original unfiltered base grid.

| Transfer table | Grid | D⁺ | D⁻ | (D⁺ + D⁻)/2 | (D⁺ − D⁻)/2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 128³ | 29.4304 | −14.1608 | 7.6348 | 21.7956 |
| Original | 256³ | 29.4790 | −14.1578 | 7.6606 | 21.8184 |
| Denser | 128³ | 29.4301 | −14.1606 | 7.6347 | 21.7953 |
| Denser | 256³ | 29.4787 | −14.1576 | 7.6606 | 21.8181 |
| Full seed | 256³ | 29.4791 | −14.1591 | 7.6600 | 21.8191 |

Reversing both axes changes the sign of the larger contrast. A tidal eigenvector defines an axis with no preferred sign. Averaging over the two signs on each axis removes this ambiguity. The resulting contrast changes by at most 0.026 × 10⁻⁶ between meshes and 0.000051 × 10⁻⁶ between transfer tables. This estimate is smaller than the absolute error in the unperturbed target. Whether that error cancels between directions requires a time evolution for each direction. The response to the four applied fields is a **prediction from static fields**. A dynamical measurement and an independent test of the information in the environmental direction remain open.

See the [numerical results](response.json), [checks](diagnostics.txt), [job script](job.sbatch), [source revision](revision.txt) and [file hashes](artifacts.sha256). No extra snapshots or restart files were written.
