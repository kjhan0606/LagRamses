# Effect of the DC14 source correction

Grammar 1754115 compared the [corrected calculation](../ddo133_tracer_1754110/README.md) against 1754103. All QUMOND coefficients agreed to 1e-12 km/s. At 30 Myr the change in the DC14 vector is 0.0197–0.0210 km/s, or 1.27–1.33% of the corrected six-ring contrast norm. This ratio compares the size of a vector change to the signal. It does not measure the fractional change in the norm itself.

At 30 Myr refining the gas grid from 1 to 0.5 arcsec while doubling the azimuthal sampling changes the contrast vector by 0.0222 km/s. Changing the gravity mesh at fixed gas sampling changes it by 0.0498 km/s. Moving the walls changes it by 0.0010 km/s. The nonlinear correction on the finest gas mesh is 0.0392 km/s. The gravity mesh effect on the full contrast exceeds this correction, while the mesh effect on the nonlinear correction itself is 0.0036 km/s. Further gravity refinement is needed for precision templates.

[Paired differences](products/correction.csv) · [Numerical sensitivities](products/comparison.csv)
