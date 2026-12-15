# DDO 47 outer-disc template calculations

Grammar array 1756508 used c554a265 and the [input specification](../ddo47_inputs/README.md). The six tasks pair natural and robust H I imaging at 37.4, 30 and 55 degrees respectively. Both maps were smoothed to a circular 18 arcsec beam. A 320 arcsec sky aperture captures more than 99.99 percent of each signed integral. Negative flux is redistributed within deprojected annuli, conserving the signed total. Gas includes a 1.33 multiplier for helium.

The 32 kpc periodic reference calculation assigns the same gas map and exponential stellar disc to both models. Vertical scale heights are 0.20 and 0.30 kpc respectively. QUMOND uses the simple interpolation function without an external field. The Newtonian comparison adds a spherical NFW halo set by the trial stellar mass. Inward accelerations average 512 directions at each radius. Each bend subtracts the mean endpoint log acceleration from the middle value. The 256³ sweep varies V-band stellar M/L, with a 512³ repeat at unity only.

At 37.4 degrees and unit M/L the fine-grid outer bend difference is +0.02260 dex for natural and +0.02574 dex for robust weighting. The 45 arcsec separation is just 1.986 times the conservative deprojected beam width. These profiles are conditional on the simplified stellar morphology, fixed geometry, distance and periodic box. No velocity table was used. This is a candidate forecast with prior global kinematic exposure.

[Forecast](../ddo47_power_1756520/README.md) · [Natural nominal rings](0/products/rings.csv) · [Robust nominal rings](1/products/rings.csv)
