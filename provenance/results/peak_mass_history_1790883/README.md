# Gas accumulation at l_PP from z = 99 to 98.25

Grammar 1790883 used 2482e123. The QUMOND and Newtonian baryon
runs reached step 8, and ΛCDM reached step 9 at the same scale factor.
The radius and enclosed gas masses reproduce [1790840](../peak_common_volume_1790840/).
Masses are in solar masses. All columns are rounded independently.

| Model | Initial | Final | Net change |
|---|---:|---:|---:|
| ΛCDM | 4,903,323,567 | 4,906,586,367 | +3,262,800 |
| QUMOND | 4,600,538,121 | 4,600,564,420 | +26,299 |
| Newtonian baryons | 4,600,538,121 | 4,600,563,320 | +25,199 |

The initial gap of 302.785 million solar masses amounts to about
99% of the final gap of 306.022 million. The QUMOND run gained
1,100.47 solar masses more than the Newtonian control. Changing
from 8² to 16² transverse quadrature samples changes that difference
by less than 0.001 solar masses and the ΛCDM change by 6.25 solar
masses. Neither difference bounds errors in time stepping, advection
or the force solver.

We integrate gas density in the same comoving sphere of radius
378.632 kpc/h at z = 99 and at the output. The centre stays at
the registered IC position. The calculation uses the initial GRAFIC
gas contrasts, the tagged gas leaves at the output and the recorded
mass units. It reproduces the previous gas contrasts for both
quadrature orders at the first epoch. The net change includes
advection across the fixed boundary.

Let Q denote QUMOND, N the Newtonian baryon control and L ΛCDM.
Q and N have identical density and velocity inputs, executable,
background and time steps. L has its own initial conditions and
expansion history. The difference in enclosed mass obeys

    L − Q = (L₀ − Q₀) + (ΔL − ΔN) − (Q − N).

Here Δ denotes final minus initial mass, and N₀ = Q₀. The code
integrates the cellwise differences directly to avoid subtracting
two large masses when measuring the gravity response. The small
difference in mean baryon mass between the two cosmologies is
included in the initial gap. Each history uses its own mass scale.
The identity does not isolate a pure CDM contribution in ΔL − ΔN.
Q − N measures the change in the baryon-only calculation when
switching the gravity solver. It is not the effect of applying that
switch to a ΛCDM initial field. None of the apertures defines a
bound halo or a galaxy.

The first analysis attempt 1790869 stopped because the check added
the stored fine minus coarse difference to the fine density instead
of subtracting it. The rerun corrected the sign without changing
the 1e−15 tolerance. The prior simulations were unchanged.

Grammar 1790887 applies the same method to q_PP. Jobs 1790888 and
1790889 request step 160 at l_PP and q_PP after the corresponding
checks pass. No analysis writes snapshots or backups. Run
`sha256sum --strict -c artifacts.sha256` here to check the compact copy.
