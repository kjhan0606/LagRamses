# Initial gas response to a change in external gravity

The [earlier DDO 154 experiment](../iv_disc_1894638/README.md) put the
same disc, prepared at zero external field, into two different fields.
We now prepare a disc at 0.003 a₀ and apply 0.03 a₀ to a copy at time
zero. Both fields point along positive z. We also prepare a separate
disc at 0.03 a₀. That disc tests drift in a constant strong field.
It has different initial velocities and cannot stand in for a gradual
increase applied to the weak-field disc.

## Initial conditions and numerical checks

[Grammar job 1894890](../iv_equilibrium_1894890/) kept the column
mass and vertically integrated gas pressure of every 128³ GRAFIC
column. We set the squared dispersion in each column to the ratio of
these integrals. The movable density follows exp(−Φ/σ²), normalized
to the column mass after accounting for the uniform density floor.
At each iteration we recomputed the QUMOND potential from the stellar
density and updated gas distribution on the full 20 kpc periodic mesh.
The vertical field breaks reflection symmetry. We wrote all z planes
separately. Reversing the field and reflecting the source reflected
the potential to relative L2 error below 1.2e−15.

The [weak](../iv_equilibrium_1894890/weak/iteration.csv) and
[strong](../iv_equilibrium_1894890/strong/iteration.csv) candidates
reached relative mass changes below 2e−5 in 121 and 88 iterations.
The largest relative column change over the radial range used here
was below 3.2e−5. We used the radial gravitational and pressure forces
to assign rotation. Where the formal squared speed was negative or
the density was at most ten times the floor, we assigned zero speed.
The first exception affected 0.53% and 0.84% of the gas mass,
respectively. The largest affected fraction in any measured ring
was 0.063%. These are initial candidates for an adiabatic evolution.
Neither the iteration nor a single step establishes lasting equilibrium.

Each branch passed a native CPU lagRamses step. The saved forces
agree with the discrete reference for the starting density within
8.3e−14 in relative L2. This checks a uniform mesh with the same
discretization. It does not bound the error of an AMR calculation.

## What moves first?

Grammar 1894901 measured the change of each velocity component per unit
time over the first step. At 5.876 kpc the switch increases the outward
velocity by 0.1822 km/s per Myr relative to the weak control. The mean
increase over the three outer rings is 0.1734 km/s per Myr. Across all
seven rings the L2 norms of the constant-field radial changes per time
are 0.58% (weak) and 0.67% (strong) of the differential response. The
azimuthal response is much smaller than the corresponding drift of the
controls. The steps span 0.13849, 0.20261 and 0.13849 Myr for the weak,
strong and switched cases, respectively.

[Changes by ring](changes.csv) · [Summary](summary.json)

## Which force enters the RAR?

At 5.876 kpc the gas centroid lies 0.233 kpc below the stellar plane
in the weak candidate and 1.338 kpc below it in the strong one.
These offsets arise during preparation with fixed stars in a finite
periodic volume. They are not observed displacements or a prediction
for live stellar discs. In particular the strong candidate is thick
and requires a box-size test. For the force comparison we weight each
horizontal position by its gas column and compare the two cells
straddling the stellar midplane with the gas-weighted average over
the full column. Both g_bar and total gravity use the same weights.

| Starting gas | Applied field | D from midplane gravity (dex) | D from gas-weighted gravity (dex) |
| --- | --- | ---: | ---: |
| Weak | Weak | +0.06812 | +0.06313 |
| Weak | Strong | −0.08952 | −0.09076 |
| Strong | Strong | −0.13780 | −0.10616 |

D is the mean outer minus inner log residual relative to the empirical
RAR. With the same starting gas, the change is about −0.158 dex at the
midplane and −0.154 dex across the gas. For the independently prepared
strong disc the choice shifts D by +0.032 dex. The usual azimuthal
median at the midplane is provided separately as "standard".

[Force profiles](layer.csv) · [RAR contrasts](layer.json)

Grammar job 1894903 extends the three branches to 20 Myr. It uses the
same binary and initial states, and compares the gas layer to the
midplane at the endpoint. The hydro runs omit cooling, star formation
and feedback. The target is the short-term response of a prescribed
disc. A comparison of field histories at the same final field still
requires a time-dependent forcing term and the same initial state.
