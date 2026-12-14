# DDO 52 major-axis velocities after beam averaging

[Grammar job 1747795](slurm_accounting.txt) used the [archived forces and
beam protocol](../ddo52_outer_1746240/README.md) at revision 9c1c06a.
The [24 cases](axis_beam.json) cover both mass maps, three tracer
brightness patterns and four polar samplings. No new snapshots were made.

The table brackets the smallest maximum absolute line-of-sight velocity
residual in km/s across six apertures after fitting one systemic velocity
and a centred spherical halo with nonnegative shell masses. The finest
integration uses eight times the native samples per axis on the same
interpolated force field. A is the cosine amplitude of the tracer light.

| Mass map | Cold point optimum | Beam A = 0 | Beam A = −0.2 | Beam A = +0.2 |
| --- | ---: | ---: | ---: | ---: |
| Natural | 2.1463 | 0.8514–1.9514 | 0.7811–1.9513 | 0.7241–1.9515 |
| Robust | 2.2814 | 0.8686–2.1382 | 0.7970–2.1380 | 0.7402–2.1384 |

In every case the numerical lower bound is positive and the feasible
upper bound lies below the unblurred optimum. The beam reduces the
mismatch. The bounds do not locate the new optimum precisely.
The constant-acceleration control admits a fit within 1e−6 km/s.
The intervals bracket an optimisation problem and carry no statistical
coverage. Sampling densities probe integration and halo discretisation
at fixed gravity resolution. The model excludes gas pressure, streaming,
spectral masking and halo asymmetry. No observed velocities enter the fit.
