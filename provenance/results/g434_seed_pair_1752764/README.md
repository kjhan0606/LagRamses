# Single loaded black hole in a synthetic expanding CDM and gas box

Grammar 1752764 ran the two cases with one core, 8 GiB and a 15 minute
limit using build 1752438. The input and result manifests passed. See
effective_paths.txt for the absolute namelists. No output or backup
directories appeared. The solver completion marker covers the two
integrations. Job 1752813 separately verified the source budgets.

The z=49 GRAFIC fields and stellar tables come from the 1752410 test.
Each box receives the same additional 1e-8 code mass at the centre of
an L4 marked cell, without debit from the gas. The cap is L10 because
the initial cloud radius is 4/(a 2^levelmax) box lengths, about 0.195
at L10. A cap of L5 would give 6.25. The cap does not assert actual
L10 force resolution. The two decks differ only in sink_AGN. Bondi
accretion is active in both, with no fresh seeding. The thermal branch
uses X_floor=1e-12 and TAGN=0 for the test. Dust and transport of
radiation are disabled. This is a coupling test, not a seeding model.

At coarse boundary 2 (a=0.02455482946), the first positive thermal event
followed identical accepted accretion rows and identical pre-AGN inventories
including 75 star particles. The on case added 7.70678e57 erg to gas,
the off case zero. Relative to 5.70083e58 erg radiated, the accepted
fraction is 0.135187. The legacy energy function multiplies the retained
mass by 0.15 times 0.1 times (3e10 cm/s)^2. The radiation ledger multiplies
gross mass by 0.1 times (2.99792458e10 cm/s)^2. Their ratio is therefore
0.15 times 0.9 times the squared speed ratio. Keep this convention explicit
before comparing feedback efficiencies. The input model was left unchanged.

The donor audit includes total metals, eleven elements and the marker.
Counting the physical BH once and including radiated mass gives maximum
absolute drift below 9e-16 in code units across the five recorded pre-AGN
boundaries. The 2109 receipts per case after the final such boundary were
checked locally and excluded from that global comparison. After the first
heat input the clocks diverge. The final star counts and BH masses at
equal step number cannot establish suppression at fixed cosmic time.
This run does not test MPI, natural seeding, jets, restarting or QUMOND.
