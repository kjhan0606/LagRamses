# Cooling epoch comparison across a fixed AMR boundary

Grammar jobs 1766012 and 1766013 used the same experimental executable
from build 1765995, the same z=99 GRAFIC fields and the same proper-time
integration. Only the epoch at which the cooling table and the physical
density and temperature conversion factors were evaluated differed. A
weak density wave with amplitude 10⁻⁵ occupied a periodic box with 3,584
level-4 and 4,096 level-5 leaves. The leaf weights in the energy sum
were their comoving volumes. The three step sizes reached the same
scale factor, 0.0104688456239153.

| Cooling coefficients | Job | Δ ln thermal energy, 0.170 minus 0.085 | 0.085 minus 0.0425 |
|---|---:|---:|---:|
| Existing sampling | 1766012 | +1.91006e-4 | +9.48290e-5 |
| Common midpoint | 1766013 | −5.47646e-6 | −2.75292e-6 |

The differences decreased by factors of 34.88 and 34.45. The remaining
difference approximately halved with each timestep refinement. The
check exercises both occupied refinement levels at common time steps
before reionization. Adaptive mesh changes, time subcycling, nonlinear
collapse and stellar or AGN sources are outside this experiment.

Both jobs completed with exit status zero. The manifests were verified
on Grammar. Each job used about 470 MiB for logs, kick ledgers, executable
and inputs. Both omitted snapshots and backups.
