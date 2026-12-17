# Forward H I prediction for stationary DDO 154 wave profiles

Grammar tasks 1766893_0 and 1766893_1 completed with exit 0 in 78 and 43 s, respectively. They use the verified 384 cubed relaxed wave profiles and the previously registered AW605 data. The inputs contain the same tracer geometry, pressure support, dispersion, channel integration and beam convolution as the [transient comparison](../ddo154_evolved_cube_1766795/README.md). We evaluate linear and shape-preserving cubic interpolation between native rings, with zero speed at the centre. The task dependency was updated from the whole parent array to the successful 384 cubed task because only that task supplies the ring table. The output consists of compact aperture spectra and summaries.

| Beam, 0.10 kpc tracer | Position | Relaxed minus initial wave centroid, absolute (km/s) | Relaxed wave minus nominal NFW, absolute (km/s) |
| --- | ---: | ---: | ---: |
| Natural, smoothed to 15 arcsec | ±15 arcsec | 0.082–0.089 | 1.28–1.47 |
| Natural, smoothed to 15 arcsec | ±30 arcsec | 0.091–0.095 | 0.49–0.68 |
| Native robust | ±15 arcsec | 0.100–0.107 | 1.80–2.02 |
| Native robust | ±30 arcsec | 0.113–0.117 | 0.55–0.76 |

Each range combines both sides and both interpolants. The equilibrium correction is substantially smaller than the conditional core versus NFW difference. The result measures shifts in a model template conditional on chosen baryons, gas geometry, particle mass, and halo envelope. The observed centroids show substantial left-right asymmetry, and both beam weightings share the same underlying visibility data. Neither the centroid difference nor the normalized spectral residual provides a detection significance. The 25 kpc box and lower-resolution stationary forces were compared at the intrinsic rings; their aperture spectra have not been propagated. The archive retains the finite-box and fixed-source qualifications of the underlying wave experiments.
