# Full-resolution G451 zoom comparison at redshift 99

Job 1802464 regenerated both five-level initial conditions in single precision. The reference was the original double-precision calculation. We compared every GRAFIC field on every grid from level 8 through level 12. Both precisions gave identical headers and refinement flags and positive initial gas densities. Each QUMOND writer loaded the corresponding ΛCDM white noise. The recorded numbers below use the original mask including the padding around the halo trace.

| Model | Marked fine cells | Relative L2 error in gas density contrast | Largest relative L2 error among gas velocity components |
| --- | ---: | ---: | ---: |
| ΛCDM | 30,902,928 | 7.463e-07 | 0.0001191 |
| QUMOND | 30,902,928 | 2.154e-06 | 0.0004226 |

Small fluctuations about the local bulk velocity require a separate comparison inside the traced parent cells. The norms in the table include the bulk velocity. The single-precision ΛCDM writer used 16,302,368 KiB of peak resident memory in 25 minutes 3 seconds, compared with 32,491,356 KiB in 31 minutes 2 seconds for the original writer. Scaling the single-precision peak by the finest convolution volume projects 417 GiB for G487 and 392 GiB for G503. These are resource estimates, not measured peaks on the elongated meshes.
