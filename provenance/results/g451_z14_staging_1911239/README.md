# Continuing G451 from redshift 19 to 14

The restart uses the two verified snapshots at redshift 19. It
keeps 32 MPI ranks in Lambda CDM and 64 ranks in QUMOND, with the
same domain boundaries. The scheduler checks the measured cost of
the latest updates, the per-rank memory headroom and the space
required to save the next pair. Each effective namelist requests
one dump at a = 1/15. The fixed output and backup intervals are
both one billion steps.

Grammar jobs 1911239 and 1911240 completed successfully at
source revision 3feeb068dbd6b11941322a6a0ac3283b256eed31.
The [restart test](../../tools/test_g451_rank_epoch.py) used
synthetic snapshots, the verified executable fingerprints and
the archived stellar source tables. It preserved three stellar
particles in each model and one sink in Lambda CDM and matched
one new stellar birth per model to the synthetic birth ledger.
Only the checkpoint number, step cap and output epoch changed
in each effective namelist. Lambda CDM kept HLLC fluxes and
QUMOND kept LLF fluxes with sound-speed-limited slopes.

The [submission test](../../tools/test_g451_forward.py) checked
the dependency for both integrations, the paired mass census
and the RAR and resolution analyses. It also covered an input
where the QUMOND checkpoint number is one higher than Lambda CDM's.

The production schedule continues through redshift 19. Use the
stellar and gas measurements at that epoch to decide whether
to start the additional integration. Its wall time and memory
allocation depend on the completed redshift-19 jobs.

The Grammar result hashes are

    0b1dc188681ef37da21a93d78f1eb0effd6a9ad40554bffa12fedd9b2549e6b9  /gpfs/kjhan/RAR_QUMOND/analysis/g451_rank_epoch_1911239/staging.json
    9b6c9cf6add04da55a96fe546aa33c687e10accc78066663b818e9f3979e5a52  /gpfs/kjhan/RAR_QUMOND/analysis/g451_forward_1911240/test.json
