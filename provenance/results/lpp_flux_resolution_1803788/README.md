# Resolution dependence of the fixed-aperture gas excess at the ΛCDM-selected site

At redshift 84.471 we repeated the 33-cell gas transport measurement at the same comoving positions using the earlier pilot normalization. The two runs within each resolution use the same initial density and velocity fields of ordinary gas in a baryon-only background. The L13 and L14 runs read the same pilot input fields on the common levels. The L14 initial field also contains an additional level of fine-scale modes. The comparison changes the highest initial level and the mesh used for subsequent evolution together. The native maximum comoving cell widths are 12.21 and 6.10 kpc/h. Both mesh pairs use the same executable. The QUMOND L14 run resumed from a checkpoint. Newtonian and QUMOND runs were compared at the same step and redshift.

| Finest level | Newtonian density gain | QUMOND density gain | QUMOND minus Newtonian gain | Ratio |
| --- | ---: | ---: | ---: | ---: |
| 13 | 1.2046741e-4 | 2.2965554e-4 | 1.0918813e-4 | 1.906371 |
| 14 | 1.2046749e-4 | 2.2965787e-4 | 1.0919038e-4 | 1.906389 |

The mean excess gain rises by 0.00206% relative to the L13 value. The QUMOND gain exceeds the Newtonian gain in all 33 cells at both resolutions. These increments refer to gas density divided by the cosmic mean at each epoch. The integrated quantity covers a radius of 0.78125 comoving Mpc/h. Agreement of this coarse aperture integral does not bound the local AMR force error or establish the numerical accuracy of a galactic rotation curve. The [calibrated pair](../lpp_force_flux_1803782/) uses a different initial normalization and gives a gain ratio of 1.897 at L14. The resolution comparison applies only to the pilot normalization and this site.

Grammar job 1803788 postprocessed four existing snapshots. The runner checked the HDF5 digests and the location of the registered original seed. No IC files or snapshots were generated. The output manifest can be verified within this directory.
