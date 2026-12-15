# Formation of one black hole on a fixed QUMOND hierarchy

Grammar 1755254 used build 1755163 (d8827b5) and runner 3c9e578.
The eight synchronized steps used a serial composite field solve, no CDM,
no regridding and no snapshots. The two a=0.02 cases share a synthetic
overdensity and opposed gas streams. The control suppresses star formation.
The preloaded regression case starts at a=0.4 with different gas and time
steps. It cannot isolate the effect of changing the initial black hole.

At step 2 (zero based), 159 star particles were present at the search.
One seed formed, with the configured mass of 100,000 solar masses.
The post-step star count of 245 includes stars formed later in the step.
The gas debit and sink gain differed by at most 2.19e-16 in code mass.
Accretion and thermal feedback first appeared at step 3. The empty case
never formed stars or a black hole. The preloaded case retained one body.

The first postprocessor (1755262) wrongly required eight search records
even for the preloaded case. Revision 8017d49 checked zero, eight and three
searches respectively, plus all eight mass intervals for each case.
Grammar 1755266 compared 17 deposition integrals per case to physical mass
reconstructed from birth and retained gas. The largest absolute discrepancy
in the fresh case was 4.14e-24 in code units. Counting the physical hole once
and adding the radiated 10 percent of gross accretion gave maximum absolute
mass drift 1.56e-15 for an initial mass of 1.00000002424806.
The H and He debits at creation agree with the primordial mix. The test
has no leverage on a nonzero metal debit at formation.

The separate Newtonian CDM synthetic test (1755132, build 1755081)
had no nonfinite ledger rows and relative mass drift 5.33e-15 including
radiation (1755145). The two tests have different initial states and source
timing. Neither establishes an observable RAR difference, force convergence
at AMR boundaries or a cosmological black hole formation rate.

The subdirectories preserve the original manifests and small diagnostics.
Raw logs and input trees remain in the GPFS directories named below.

- /gpfs/kjhan/RAR_QUMOND/runs/qumond_fresh_1755163
- /gpfs/kjhan/RAR_QUMOND/analysis/qumond_balance_1755266
- /gpfs/kjhan/RAR_QUMOND/analysis/g434_fresh_mass_1755145
