# Transfer of static bend predictions to the projected gas

Grammar 1757425 at 7b12a3c1 verified identical parent hashes for the [72-step](../ddo133_beamflow_1757418/README.md) and [144-step](../ddo133_beamflow_1757419/README.md) runs. All 288 sampled states per run had positive gas density, no timestep subdivisions and mass and torque-corrected angular momentum residuals below 1e-11. Every stored bend vector was recomputed from the velocity arrays.

At 121, 132, 143 and 154 arcsec take the middle value minus the neighbour mean of twice log10 of the QUMOND to halo speed ratio. Compare the sign component by component to the cold circular prediction. The peak is the position of the largest absolute component, irrespective of sign. No minimum amplitude cut is applied. For each beam and halo the 96 vectors combine four gravity maps, two centres and twelve epochs. These are correlated sensitivity tests. Neither the sign count nor the peak count is a classification probability.

| Comparator | Stage | Same sign / 384 | Same peak / 96 | Negative vector dot product / 96 | RMS (dex) |
|---|---|---:|---:|---:|---:|
| NFW | Intrinsic gas | 295 | 47 | 0 | 0.00344 |
| NFW | Natural beam | 329 | 20 | 10 | 0.00243 |
| NFW | Robust beam | 325 | 38 | 32 | 0.00279 |
| DC14 | Intrinsic gas | 264 | 24 | 6 | 0.00488 |
| DC14 | Natural beam | 198 | 68 | 48 | 0.00258 |
| DC14 | Robust beam | 210 | 68 | 48 | 0.00345 |

The cold values are 0.00426 dex for NFW and 0.00234 dex for DC14. Applying pressure support alone gives 0.00404 and 0.00466 dex respectively. With the two synthetic beams, changing the force source from robust to natural weighting changes the projected bend vectors by 26.4–29.5 percent of the robust-map RMS for NFW and 21.2–26.8 percent for DC14. The largest pooled RMS timestep change among the six rows is 0.00242 percent of the projected signal. Spatial convergence and alternative gas physics remain open.

For NFW, many individual signs agree even when the largest absolute bend moves. For DC14, half the projected vectors have negative dot product with the cold prediction despite frequent peak agreement. A radius alone discards sign and amplitude. Project each forward model before evaluating the complete correlated vector. The shift from intrinsic to synthetic includes the fixed sky aperture, centre offsets, line fitting and beam convolution. This is a noiseless experiment in fixed potentials with no live halo or observed velocity profile.

[Summary](products/summary.csv) · [All cases](products/cases.csv) · [Map dependence](products/maps.csv)
