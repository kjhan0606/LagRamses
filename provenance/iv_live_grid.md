# Grid test for the transient response of DDO 154

Repeat the [20 Myr experiment](results/iv_disc_1894638/README.md)
on the 256³ uniform mesh of the same 20 kpc periodic box.
Keep the physical width of each annulus fixed at 156.25 pc.
The fine grid has two cells across this width. Preserve the same
seven radii, stellar profile, halo profile, gas model, external field
strengths, disc orientation and adiabatic LLF update. Compare the
actual namelists with the archived 128³ versions, allowing changes
only in level and grid capacity.

Before evolving gas, average blocks of eight cells from the fine
initial state. Compare density, each momentum component and total
energy density to the coarse GRAFIC arrays. The input primitives
are single precision. Require agreement to 1e-6 in relative L1, L2
and maximum norms per conserved variable and an exact vertical zero.
The [original validation](results/ddo154_live_snapshot_verify_1767091/)
pins the 256³ seed. Use a fresh first-step test for each field and
apply the [same gates](iv_live_design.md) before the 20 Myr runs.

Compare strong minus weak radial and azimuthal velocities over all
seven rings. Give the relative L2 change with respect to the finer
profile, both signs, absolute shifts and the effect of unequal end
times. Compare gravity, rotation and baryonic contributions to D,
gas angular momentum and the endpoint energy residual. Repeat the
halo minus weak comparison. A sign change or a grid difference as
large as the effect precludes a quantitative interpretation of that
observable. Two mesh settings cannot establish order of convergence.

The numerical energy check interpolates between the two endpoint
densities. It does not integrate the actual trajectory. The gas response
to an abrupt field change does not predict a relaxed cosmological RAR.
