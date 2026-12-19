# Linear GR transfer functions for the parent boxes

Grammar 1790915 used the archived lagCAMB library identified in
[binaries.sha256](binaries.sha256). The primordial amplitude, tilt,
backgrounds and phase convention follow the [z = 99 parent inputs](../peak_reference_ic_1781020/).
The three expansion factors in linear.npz correspond to the initial
conditions and the two [parent clock](../peak_parent_clock_1790852/)
targets. Only an exact epoch match within relative tolerance 1e-10
allows comparison with a saved field.

For each nonzero lattice radius below 32 fundamental modes, linear.npz
gives signed baryon transfers at k in h/Mpc. The density uses the CAMB
synchronous transfer. The convergence uses the Newtonian-gauge velocity
transfer times aH/h for peculiar velocities in km/s and comoving lengths
in Mpc/h. Both use the CAMB transfer convention with the initial k²
factor divided out. To obtain a realization, use the same white noise
and MUSIC normalization as in the parent inputs. The two runs vary
AccuracyBoost and logarithmic k sampling together. Their difference
estimates numerical sensitivity and does not bound all errors.

The q tables describe a baryon-only GR universe with radiation and Λ.
They provide a reference for a phenomenological QUMOND run initialized
with a GR seed. No relativistic MOND transfer enters this calculation.
The l tables include CDM. Neither calculation evolves a galaxy.
