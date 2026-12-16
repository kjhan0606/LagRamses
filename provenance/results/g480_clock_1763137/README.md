# Independent expansion test for Group 480

Grammar 1763137 at 42a1d380 reads the [two-step integration](../g480_thermal_1763124/README.md) and repeats the [control](../g480_clock_1763136/README.md).

For a flat matter plus Lambda expansion, the [independent clock](../../tools/g480_clock.py) integrates dτ/da = 1 / √[a³(Ωm + ΩΛ a³)] from the extended GRAFIC starting scale factor. It solves for the scale factor at each code time by root finding and differences the analytic ages at the resulting endpoints. Only differences from the initial code time matter. The total is independently checked using the sum of the L8 timesteps. Cosmological parameters must agree between the header and the effective deck.

This separates consistency with the logged expansion factors from consistency with the specified background. Use the solver's Mpc conversion in all terms. Endpoint bias gives the relative time error from using the final scale factor throughout a substep. It is not a temperature error. This test does not include radiation, establish accuracy under a different expansion law or validate the galaxy model.

The [intervals](clock.json) give 6.20227387 Myr analytically and 6.20230679 Myr for the solver. The total difference is +5.308 ppm. The largest absolute interval difference is 5.475 ppm and the maximum relative scale factor deviation is 3.970 ppm. Both coarse endpoint approximations overestimate the proper duration by 10.71 percent.

Verify with `sha256sum -c artifacts.sha256`.
