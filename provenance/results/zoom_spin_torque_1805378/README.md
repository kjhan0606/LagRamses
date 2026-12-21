# What drives the change in gas angular momentum at z ≈ 49?

Gravity dominates the instantaneous rate in the six uniform 256³ runs.
Removing the longest waves raises the gravitational contribution to the
growth of mean squared specific angular momentum in QUMOND. The sign of
the response reverses in ΛCDM and in the Newtonian gas control.

We use the [same 8192 positions and three fixed comoving windows](../zoom_spin_evolved_1805341/)
at their original sizes in one 100 comoving Mpc/h volume. The cut removes
modes with 0 < |n| < 4 from the initial density and velocity fields.
The table gives the mean scalar product of gas specific angular momentum
**j** and gravitational torque per unit mass in (proper kpc km/s)² per Myr.
It measures the gravitational part of half the time derivative of
⟨|**j**|²⟩. It depends on the amplitude and orientation of **j** as well as
the local torque. It does not measure the acceleration of the entire box.

| Window | QUMOND full | QUMOND cut | ΛCDM full | ΛCDM cut | Newtonian gas full | Newtonian gas cut |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 434 | 0.466 | 1.429 | 64.25 | 59.61 | 0.00147 | 0.0000142 |
| 451 | 0.781 | 1.457 | 64.61 | 59.55 | 0.00251 | 0.0000147 |
| 470 | 3.046 | 8.564 | 361.65 | 330.44 | 0.00979 | 0.0000891 |

The QUMOND ratios are 3.07, 1.86 and 2.81. The rms gravitational torque
also rises for all three windows. A uniform acceleration cancels about
the gas centre of mass. Variations in force across each window and the
distribution of gas both enter the torque. The calculation cannot isolate
the effect of changing the force law at fixed final gas density.

## Method and checks

We interpolate gas density and momentum density, then differentiate
the mass-weighted moments including changes in mass, centre of mass and
bulk velocity. The product of the proper length and peculiar velocity
units is independent of scale factor in these coordinates. We separate
gravity, transport of mass and momentum, and the pressure gradient in
the Euler equations. The last two terms use periodic centred differences.
In [torques.csv](torques.csv), `net` uses fourth-order differences,
`hydro_disagreement` gives the rms difference between second and fourth
orders relative to the total rms rate, and `q-n` differences the two
vectors at each site before projection. The rates use Myr and **j**
uses proper kpc km/s. The projection is a signed mean over sites.

The code recovers the earlier vectors for every window and tests the
derivative against finite differences, a uniform acceleration, a torque
of known sign and a sinusoidal gradient. All pressures are positive.
For the gas-only runs we verify the saved rms acceleration. The ΛCDM
outputs precede the final gravity solve. We deposit the particles by
cloud in cell, include the gas, solve the periodic discrete Poisson
equation and take a fourth-order gradient. The two potential energies
agree with the [log values](summary.txt) to the printed precision. This
checks normalization without establishing agreement in every cell.

These fixed volumes exchange gas. The result describes one epoch in one
realization. The windows borrow their shapes from separate zoom targets.
These are early gas measurements and give no galaxy rotation curves or
RAR yet. Recovering the accumulated torques requires time-resolved data.

Grammar job 1805378 used revision 6a0c1b656. The full vector archive is at
`/gpfs/kjhan/RAR_QUMOND/analysis/zoom_spin_torque_1805378/rates.npz`.
Verify the local subset with `sha256sum --strict --ignore-missing -c artifacts.sha256`.

[The original lagRamses flux solver](../zoom_spin_faces_1805403/) gives a second estimate of gas transport at 512 positions.
