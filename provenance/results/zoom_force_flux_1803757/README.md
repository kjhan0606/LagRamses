# Early growth at fixed baryon density, velocity, and expansion history

We measured changes in the mean gas density of the same 33 parent cells at the second paired zoom site in a 100 comoving Mpc/h box. The aperture is fixed in comoving coordinates. The cells span 0.390625 comoving Mpc/h each. For both force laws the initial density, mask, and three peculiar-velocity fields agree at every initial level. The code checks file identity for all these inputs and compares the two executables byte for byte. Neither arm contains CDM. The matched endpoints have the same expansion factor and coarse-step number. All the sampled gas carries the refined-region tracer. One arm resumed from a verified checkpoint for the second endpoint. Other than the gravity switch, the effective decks differ only in the restart and input-format settings.

| Redshift | Mean gain under Newtonian gravity | Mean gain under QUMOND | Ratio of gains | Cells with larger QUMOND gain |
| --- | ---: | ---: | ---: | ---: |
| 98.246 | 3.87654e-6 | 4.14559e-6 | 1.0694 | 33/33 |
| 84.471 | 8.70660e-5 | 2.12251e-4 | 2.4378 | 33/33 |

Each gain is the change in gas density divided by the cosmic mean at the corresponding epoch (the normalized density is computed at each epoch before subtraction). At z=84.471 the difference between the two mean gains is 1.25185e-4. The ratio compares two small increments and must not be read as a ratio of final gas densities. In the independent [fixed initial mass-flux estimate](../zoom_initial_flux_1803697/) the mean predicted change is 8.33730e-5 for both baryon-only runs at this redshift. The RMS prediction errors are 3.70e-6 for the Newtonian control and 1.29e-4 for QUMOND. This is a controlled numerical comparison at one selected site in one realization. The 33 spatially adjacent cells do not provide 33 independent samples. Spatial convergence and sensitivity to the AMR boundary forces still need testing. These data do not describe bound galaxies or an observed radial acceleration relation.

Grammar job 1803757 read four previously computed checkpoints and verified their full digests against the inputs recorded in the runner. No new snapshots were written. The output manifest can be checked locally and the input manifests refer to the original files on Grammar.
