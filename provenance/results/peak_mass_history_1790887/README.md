# Gas accumulation at q_PP from z = 99 to 98.25

Grammar 1790887 used 2482e123. The same volume as at
[l_PP](../peak_mass_history_1790883/) encloses the following gas
masses in solar masses. Each entry is rounded independently.

| Model | Initial | Final | Net change |
|---|---:|---:|---:|
| ΛCDM | 4,725,145,262 | 4,726,916,676 | +1,771,414 |
| QUMOND | 4,599,594,822 | 4,599,613,908 | +19,086 |
| Newtonian baryons | 4,599,594,822 | 4,599,612,669 | +17,847 |

The initial gap is 125.550 million solar masses, or 98.6% of the
final gap of 127.303 million. The gain in the QUMOND calculation
exceeds the gain in the Newtonian baryon control by 1,239 solar
masses. This is 6.9% of the net gain in the control. The comparable
figure at l_PP is 4.4%. Neither percentage is relative to the total
gas mass or an estimate of the force enhancement. The two choices
of quadrature change the ΛCDM gain by 7.32 solar masses and the
difference between QUMOND and the control by less than 0.001 solar
masses. This test does not cover gravity, transport or time-step errors.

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
