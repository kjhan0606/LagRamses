# How accurately would the absolute velocity scale have to be known?

The [shape test](fire_mwtest_shape_2026-12-21.md) showed an improvement
when the absolute speed was specified. We have seen those results.
This diagnostic asks how much common velocity calibration error the
absolute score tolerates. It does not add noise or assume a prior.
Use the same thin predictions, native and QUMOND injections, gas
speeds and all 14 rings. The main case remains the 1 kpc beam at 60°.
Report known angles and angles derived from light separately.

Scale each target by a radius-independent velocity factor f.
For each model the rms of the log acceleration residual becomes

    S(x) = sqrt(variance(d) + (mean(d) + x)²),   x = 2 log₁₀(f).

The target is closer to the native model if S_Q − S_N ≥ 0.0001 dex
and closer to QUMOND if the reverse holds. Require the correct
decision throughout [1−p, 1+p], including both endpoints, for both
circular controls separately. Also require this for the gas in a
separate count that asks whether the original model remains closer.
Use p = 0, 0.5%, 1%, 2%, 3%, 5% and 10%. Check both endpoints and
the stationary point of the difference, if present. The test is
equivalent to asking about all shifts in the interval, not drawing
separate errors for each ring. Report the largest symmetric tolerance
up to 10% by bisection for each view. Reproduce the zero-error
classifications before interpreting results.

This model shifts measured velocities at the same angular positions.
It neither changes the orientations used to assign rings nor propagates
the change in the baryonic mass map or the halo. It describes one
coherent systematic, not an observational uncertainty budget.
