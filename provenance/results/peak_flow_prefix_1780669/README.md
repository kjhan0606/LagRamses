# Gas transport through step 24 on the fixed mesh

Grammar 1780669 read steps 0–23 from all sixteen ranks of the ongoing
QUMOND run 1780480 and Newtonian baryon control 1780594. Only use_mond
differs between the namelists. The raw prefixes remain in the Grammar
analysis directory. Their hashes and the extracted transport checks are
included here. The component order is mass, three momenta, energy.

The largest absolute volume-averaged energy residual for stages 0 to 3,
after subtracting the recorded gravity work, was 1.235e-25 or less in
code units for QUMOND and 9.423e-26 or less for Newtonian gravity.
The 114 face checksums cancelled at every step. Both runs had positive
reported minimum internal energy at all seven stages and zero limiter
activations. This exercise covers transport and the first gravity kick.

In builds/peak_qfixed_1780430/instrumented.f90, lines 514–529 take
the qh_publish path through qumond_evolution_begin. The alternative
branch calls force_fine at line 660, where the usual potential energy
would accumulate. Both runs report epot = 0. The update_time energy
ratio then tracks changes in ekin_tot without gravitational field
energy. It cannot diagnose total energy conservation in these runs.
Neither the full gravity and cooling budget nor a final snapshot was
tested here. The baryon control has no CDM halo.
