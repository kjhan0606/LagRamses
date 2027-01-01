# Baryonic physics in the G451 level-13 pilot runs

The [input audit](contract.json) compares the effective namelists used
by the two completed Grammar pilots, 1914693 (ΛCDM) and 1914869
(QUMOND). Each deck matches its staged input in 1914681 byte for byte.
The audit checked the effective decks, runtime scripts, executables,
and rank-zero logs against the run manifests. The four stellar
population and yield files have identical SHA-256 digests in the two
runs.

All 54 settings in the physics, sink, and stellar-enrichment namelist
groups agree. They specify the original cooling module with the Haardt
and Madau background, a star formation efficiency of 0.01 per free-fall
time, metal enrichment, and AGN feedback. The sink inputs enable
black-hole seeding and Eddington-limited Bondi accretion. Both runs
enable the wind, AGB, core-collapse, Type Ia, and pair-instability
feedback channels. Both disable dust mass and radiation transport.
The logs confirm channel-resolved stellar feedback and initialization
of the enrichment module. Each pilot ends with zero stars and sinks.

The two simulations use different expansion histories, gravity solvers,
AMR rules, and binaries. Both pilots use HLLC, the same explicit slope
and Courant settings, and a level-20 threshold for star formation in
gas with a tracer fraction above 0.5. The production jobs 1915476 and
1915477 point to the verified reader stage and pilot runs. Their launch
script checks those inputs, and the checkpoint preparation changes the
time and output controls for the common scale factor.
