# Zero-metal stellar return on the fixed composite grid

Grammar 1752465 used build 1752438 on one core with 8 GiB and a 15 minute limit.
The effective_namelist_paths.txt file lists the three absolute paths. The staged
files and the results passed both manifests. No output or backup directories
were present. The schedule in output_policy.txt applied to all three cases.
The run retained diagnostic tables on GPFS. The log copies here use lossless gzip.

The synthetic z=49 baryon-only box with a Lambda background advanced seven
steps on fixed L3–5 grids over 4.14847 Myr. Cooling and heating used the
endpoint clock. Star formation, stellar returns and metal transport were
active. Sinks, AGN, dust and radiation transport were off. The Newtonian
control has no CDM. The two QUMOND runs use zero external field and a field
of 0.5 a0 along +y. All 15 force epochs matched in time.

In each case 991 zero-metal births accounted for 3450 primordial ledger
entries. Of these, 488 transferred positive mass and energy. Repeated
transactions can involve the same star particle. The earliest positive
interval ended at stellar age 2.96251 Myr, which only bounds the onset.
There were no births in the unsupported open interval 0 < Z < 1e-11.
The checks join particle slots to birth identities, verify routing by
birth metallicity and compare the recorded ejecta to gas mass and thermal
energy increments. They do not validate the physical yield prescription,
adaptive boundaries or galaxy-scale RAR predictions.
