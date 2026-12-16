# Group 434 parent-grid gas convergence at z = 94.52

Grammar job 1766394 used the existing snapshot pair validated by job 1765213 and the Newtonian baryon-only control from job 1765503. The QUMOND and Newtonian arms share the baryonic initial conditions and background. The ΛCDM comparison uses its own density and velocity transfer functions. All three measurements use the same 15,116-cell zoom mask on a periodic parent grid with a physical cell width of 1.518 kpc.

| Model | Zoom-mask mass-weighted compression (Myr⁻¹) | Densest 1% mass-weighted compression (Myr⁻¹) | Densest 1% gas mass in converging cells |
| --- | ---: | ---: | ---: |
| ΛCDM | +3.29 × 10⁻⁴ | +5.18 × 10⁻³ | 100% |
| QUMOND | −2.58 × 10⁻⁵ | −2.01 × 10⁻⁵ | 0% |
| Newtonian baryon-only | −5.63 × 10⁻⁶ | −5.41 × 10⁻⁶ | 0% |

The compression is the negative divergence of the peculiar velocity evaluated with physical grid spacing. The diagnostic uses the instantaneous mass and momentum projected onto the parent grid. The densest 152 cells are selected independently in each arm. Their mean density in units of the box mean is 1.1472 for ΛCDM, 0.99959 for QUMOND and 0.99962 for the Newtonian control. The negative compression of the two baryon-only arms therefore describes weakly underdense gas. Tracking the onset of sustained contraction or inferring binding requires later epochs and native-resolution measurements.

Job 1766403 repeats the diagnostic at z ≈ 86 once the ΛCDM–QUMOND snapshot pair (1765635) and Newtonian continuation (1766352) have passed their checks. These analyses read existing snapshots and save small JSON tables.
