# Can a missing gas response mimic a different gravity law?

Grammar 1754066 compared the [mixed line trials](../ddo133_beamline_1754065/README.md) to noiseless templates by Euclidean distance in twelve third-harmonic coefficients. For each gravity family we kept the smallest distance over the allowed gas settings. We compared QUMOND separately to NFW and DC14. No fits to the noisy realizations enter the template library. The omission test removes the generating speed and damping pair from both families before classification.

| Beam | Mean balanced accuracy vs NFW | Mean vs DC14 | Worst vs DC14 | QUMOND recall in worst DC14 comparison |
|---|---:|---:|---:|---:|
| Robust full | 99.0% | 95.3% | 82.6% | 65.3% |
| Natural full | 98.3% | 95.5% | 83.7% | 67.4% |
| Natural additional | 99.0% | 96.0% | 84.7% | 69.4% |

All table values omit the generating pair. We weighted the two true classes equally and averaged over four settings. With all templates available every balanced score was at least 99.3%. The weakest DC14 comparisons all occur at zero pattern speed and damping 0.5. When that response is absent all DC14 injections are classified correctly, while 44–50 of 144 QUMOND placements are classified as DC14. The available responses all rotate, so these tests extrapolate to a stationary pattern.

The overlapping translations and shared radio data preclude independent binomial error bars. The exercise holds geometry, mass assignment, spherical halo shape and intrinsic line widths fixed. It tests one synthetic galaxy and provides no evidence favoring a gravity law. Future comparisons should include slower patterns, pressure support and halo distortions before opening target velocities.

[Per-class and corner scores](scores.csv) · [Code](run.py)
