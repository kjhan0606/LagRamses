# NGC 7793 rotation-curve provenance

All 46 velocities in the SPARC NGC 7793 mass-model file can be matched uniquely to original tables from two studies. The match uses the original angular radius converted to the SPARC distance of 3.61 Mpc, a radius tolerance of 0.012 kpc, velocity agreement within 0.5 km/s, and exact agreement of the printed uncertainty. The largest radius difference is 0.0103 kpc. Ten SPARC speeds are rounded relative to the source. [SPARC mass-model table](https://astroweb.case.edu/SPARC/MassModels_Lelli2016c.mrt) · [Matches and input hashes](summary.json)

| Observational source | All SPARC rows | SPARC radial range (kpc) | Rows in the compiled RAR pilot |
|---|---:|---:|---:|
| Dicaire et al. Table 2, 3.6 m Hα | 18 | 0.11–0.70 | 0 |
| Dicaire et al. Table 3, 36 cm Hα | 21 | 0.87–4.38 | 20 |
| Carignan & Puche Table III, pressure-corrected H I | 7 | 4.73–7.87 | 5 |

SPARC uses a subset of each original Hα curve. The H I matches use Carignan & Puche's \(V'_{\rm rot}\) column, after the pressure-support correction. Their first three rows are older optical data and were excluded from the H I comparison. The existing 25-radius LagRamses pilot therefore combines 20 optical and five radio points. The overlapping source values and their SPARC copies represent the same observations and should enter the analysis only once. [Dicaire et al. Tables 2–3](https://doi.org/10.1088/0004-6256/135/6/2038) · [Carignan & Puche Table III](https://adsabs.harvard.edu/pdf/1990AJ....100..394C#page=5)

## Comparison at common Hα and H I radii

The 36 cm Hα and pressure-corrected H I curves share 13 angular radii from \(60''\) to \(420''\) and both adopt \(i=47^\circ\). From \(240''\) to \(420''\) (4.20–7.35 kpc at 3.61 Mpc), the reported speeds fall by 31.0 km/s in Hα and 22.2 km/s in H I. Across these seven shared outer radii, the median signed H I minus Hα difference is +8.4 km/s. At \(420''\), the values are \(94.5\pm4.6\) km/s in H I and \(85.5\pm14.7\) km/s in Hα. The two measurements use different orientation treatments and error estimates. The corresponding residual difference is descriptive and does not establish an inconsistency or a likelihood for the outer slope. [Common-radius values](summary.json) · [Dicaire et al. analysis](https://arxiv.org/abs/0802.2545) · [Carignan & Puche analysis](https://doi.org/10.1086/115523)

The comparison gives a direct scale for the sensitivity of outer RAR residuals to the observational input. The existing pilot switched from Hα to H I between 4.38 and 4.73 kpc. Residuals around that transition should be interpreted with the measurement provenance and a model for radius-dependent inclination and correlated errors. The separate THINGS analysis reported a milder outer decline and discussed the inclination uncertainty. [de Blok et al. 2008](https://doi.org/10.1088/0004-6256/136/6/2648)

## Effect on the existing gravity-model residuals

Eleven of the common Hα and H I radii occur in the archived 25-radius compiled pilot. We used the original QUMOND prediction at \(M_\star/L_{3.6}=0.5\) and the original held-out Newtonian-plus-NFW prediction at each of these radii, without additional interpolation or fitting. The H I and Hα velocities at each radius then give separate residuals \(V_{\rm model}-V_{\rm obs}\) and \(2\log_{10}(V_{\rm model}/V_{\rm obs})\). The latter equals the log acceleration residual at fixed radius. [Reproducible comparison](compare_pilot.py) · [Per-radius results](pilot_tracer_sensitivity.json)

| Fixed pilot prediction and observational tracer | RMS speed residual, 11 shared radii (km/s) | RMS speed residual, five outer radii (km/s) | RMS log acceleration residual, five outer radii (dex) |
|---|---:|---:|---:|
| QUMOND with Hα | 8.07 | 10.89 | 0.096 |
| QUMOND with H I | 7.40 | 8.77 | 0.072 |
| Newtonian plus fitted NFW with Hα | 15.30 | 20.91 | 0.173 |
| Newtonian plus fitted NFW with H I | 13.81 | 17.62 | 0.141 |

The outer pilot subset contains \(240'',270'',300'',390'',420''\). The \(330''\) and \(360''\) points were outside the original pilot selection. At \(420''\), the fixed QUMOND residual is +20.7 km/s relative to Hα and +11.7 km/s relative to H I, a change of 0.087 dex in the acceleration residual. At \(270''\), it changes from +0.2 km/s to −8.2 km/s. The tracer choice therefore affects both the magnitude and, at a shared radius, the sign of the residual. The original NFW fit was trained on other radii of the composite SPARC curve. The RMS statistics quantify the effect of exchanging observations at fixed model predictions. They do not account for radial covariance, systematic deprojection differences or fit freedom. No new simulation or cosmological model fit was run.

The numerical [source transcription](primary_curves.csv) uses [the Dicaire preprint PDF](https://arxiv.org/pdf/0802.2545), SHA-256 `42d24371c64db5657b8bcc0ecc892b79322f464bc329208682df57d2357930b8`, and [the ADS scan of Carignan & Puche](https://articles.adsabs.harvard.edu/pdf/1990AJ....100..394C), SHA-256 `6bf6d4795319b970f3d242e9f0da6394df721ed4e797c7aeab66742b3cdc2600`. The [audit](audit.py) also reads the workspace copies of `data/sparc/MassModels_Lelli2016c.mrt` and `reports/ngc7793_compiled512_nfw_holdout_1273169/ngc7793_observed.csv`. Two executions returned identical matches, and both primary Hα angular grids were checked against their table endpoints and spacing.

An outer-only test now holds both tracers out of the halo fit and checks how far nearly equivalent inner NFW fits can reproduce the measured speed decline. [Outer rotation-curve test](../ngc7793_outer_holdout_20261203/README.md)
