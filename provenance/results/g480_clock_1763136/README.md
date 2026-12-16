# Independent clock regression on Group 434

Grammar 1763136 at 42a1d380 checks the [three-step reference](../lcdm_g434_stellar_start_1752802/README.md) before the Group 480 measurement.

For a flat matter plus Lambda expansion, the [independent clock](../../tools/g480_clock.py) integrates dτ/da = 1 / √[a³(Ωm + ΩΛ a³)] from the extended GRAFIC starting scale factor. It solves for the scale factor at each code time by root finding and differences the analytic ages at the resulting endpoints. Only differences from the initial code time matter. The total is independently checked using the sum of the L8 timesteps. Cosmological parameters must agree between the header and the effective deck.

This separates consistency with the logged expansion factors from consistency with the specified background. Use the solver's Mpc conversion in all terms. Endpoint bias gives the relative time error from using the final scale factor throughout a substep. It is not a temperature error. This test does not include radiation, establish accuracy under a different expansion law or validate the galaxy model.

All 48 pairs of level, endpoint and solver seconds reproduce their archived entries. The original fractional errors conditional on logged scale factors agree within 10⁻¹³. Using the independent expansion instead gives 10.097025715 Myr compared to 10.097079363 Myr from the solver. The solver difference is +5.313 ppm, with largest absolute interval difference 5.610 ppm and maximum relative scale factor difference 3.972 ppm. The previous signed total difference of −5.21 ppm used the logged expansion factors. These two reference durations differ enough to reverse the sign. The three endpoint estimates overstate the independently integrated times by about 10.71 percent.

See [all intervals](clock.json). Verify with `sha256sum -c artifacts.sha256`. Group 480 job 1763137 depends on thermal job 1763124 and will check its own starting header.
