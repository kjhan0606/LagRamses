# Does the initial spectrum predict weak local gas structure?

Grammar 1777908 integrates the L14 input tables at z = 99 with the
normalized weight (1−r²/R²)³ for r < R. The spherical Fourier response
is F(x) = 945 j₄(x)/x⁴ with x = kR. We checked this expression against
direct radial integration. The inner radius is 8 cells (0.048828125
comoving Mpc/h). The nested statistic subtracts the concentric mean at
16 cells using F(x)−F(2x). A constant background cancels. The mass
in mass.csv labels the unweighted sphere at mean density.

| Gas contrast rms | Q seed | LCDM | Q/LCDM |
|---|---:|---:|---:|
| Predicted inner | 7.949e−4 | 0.06469 | 0.01229 |
| Measured inner | 7.180e−4 | 0.08063 | 0.00890 |
| Predicted inner minus outer | 4.918e−9 | 0.02118 | 2.322e−7 |
| Measured inner minus outer | 3.270e−9 | 0.02065 | 1.584e−7 |

[Measurements](../peak_nested_gas_1777881/) sample one selected region.
Predictions average over random phases in a 100 Mpc/h box. The calculation
uses the [shell and continuum method](../peak_mass_transfer_1775751/)
with an L14 axial Nyquist cutoff. Changing the transition between the
two integrations changes scaled moments by at most 1.71e−5. Extending
the continuum to k = 1.1e−5 h/Mpc gives a nested density ratio of
2.687e−7. The missing long modes affect the inner mean more strongly.

The adopted baryon-only GR transfer already predicts very little local
structure. The observed order of magnitude requires no change to the
gravity solver. This comparison does not model zoom interpolation or
condition the ensemble on the chosen peak. It cannot establish precision
at the level of the small change during evolution. The Q seed is a
prescription for a subsequent QUMOND run, not a relativistic MOND result.
