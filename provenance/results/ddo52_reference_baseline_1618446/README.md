# DDO 52 fixed-source reference predictions

Grammar job 1618446 completed in 29 seconds with exit code 0:0. It used one CPU. Slurm measured a peak RSS of 1,963,184 KiB for the analysis step. The job ran at revision c341b0b5050edd607a3c655a8b46e5f31676173b, passed the result and input checksums, and wrote no RAMSES snapshots. The working directory occupies 3,550,720 allocated bytes. [Accounting](slurm_accounting.txt) · [Output policy](output_policy.txt) · [Prediction tables](baseline_rings.csv)

The reference calculation used the same 64 kpc periodic box and 0.25 kpc cells for both H I maps. For each map, the QUMOND and Newtonian solves used the same stars and gas. Each Newtonian model adds a spherical halo selected from photometry and population relations. The curvature is the log inward acceleration at 72 arcsec minus the value on the power law joining 36 and 108 arcsec. The predicted contrasts use no observed circular speeds. [Mass maps and statistic](../ddo52_disc_map_20261203/README.md)

| H I weighting | QUMOND (dex) | Nominal NFW plus baryons (dex) | Nominal DC14 plus baryons (dex) | QUMOND minus nominal NFW (dex) |
| --- | ---: | ---: | ---: | ---: |
| Natural | −0.04378 | +0.01013 | +0.02838 | −0.05391 |
| Robust | −0.03528 | +0.01104 | +0.02928 | −0.04632 |

The QUMOND contrast is smaller than the halo contrast in all 36 map and halo cases. For the natural map the nominal QUMOND force-equivalent speeds at 36, 72, and 108 arcsec are 28.14, 40.89, and 55.11 km/s. The nominal NFW plus baryons speeds are 36.84, 46.12, and 51.64 km/s. The speeds are calculated from the median inward acceleration on each ring. Independent fits to the observed velocities and the validation of force convergence and periodic boundary sensitivity remain separate. The compiled lagRamses comparison at 256³ has yet to run. [All halo cases](baseline_gaps.csv)

Allowing each model to select either H I map independently gives a QUMOND range of −0.04378 to −0.03528 dex. Across both maps and the sampled halo parameters, the ranges are +0.00668 to +0.01382 dex for NFW and +0.00773 to +0.04424 dex for DC14. The closest approaches to the QUMOND range are 0.04196 dex for NFW and 0.04301 dex for DC14. These intervals describe the sampled cases at 256³ with the prescribed stellar map. [Case table](baseline_gaps.csv)
