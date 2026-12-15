# Fresh black hole test in a synthetic expanding CDM and gas box

Grammar [build 1755026](../g434_birth_1755026) at 90de543 produced
the adaptive CPU solver with Pop III, stellar enrichment, FFTW and
RAR_SINK_SITE_V1. The full build manifest passed on Grammar. The executable
SHA-256 begins 9eb1a8a1. Job 1755055 uses [runner 78c8ab6](../../tools/lcdm_g434_fresh.sbatch).
The original run directory is /gpfs/kjhan/RAR_QUMOND/runs/g434_fresh_from_1755026.

The [preparation script](../../tools/g434_fresh.py) reuses the metal-free
GRAFIC and stellar tables of 1752764. An L3 cell contains eight L4 cells
at 160 times the mean gas density. An equal decrease per other cell
conserves the mean. The two y rows have opposite x velocities of input
amplitude 100 km/s. The L3 parent carries their average momentum.
The high L4 refinement threshold was intended to limit refinement, but L5 was reached.
The 4000 comoving kpc exclusion distance limits competing seeds.
These are numerical test parameters. There is no preloaded sink.
The thermal AGN and Bondi branches are enabled, with no dust or RT.
The two runs differ only in RAR_SINK_SITE_LEDGER. The target is four
coarse updates from z = 49 with no snapshots or backups.

**Failed validation.** Both integrations completed and each created
one L5 sink. The ledger contained 29 stellar grid rows, three with
NaN dispersions for single stars. The centred second moments there
were consistent with zero. The runner stopped at the nonfinite check.
The post-failure trace hashes compare the same selected lines as the
runner. They agree, and no dumps were present. The main-step mcons
reached −0.0164. The gas, stellar, accreted and radiated masses still
require separate reconciliation before any conservation claim.
Revision 12e6906 replaces the raw variance subtraction with centred
squares and handles singletons explicitly. See the separate replay.
