# Continuing G451 from redshift 14 to 9

The continuation reads the verified G451 pair at $z=14$ on the same MPI domains. It uses 32 ranks in ΛCDM and 64 in QUMOND. Each model writes one checkpoint at $a=0.1$. The periodic output and backup intervals are $10^9$ steps. The continuation sizes its wall time from the final updates of the $z=14$ runs and checks memory and free space before submitting the integrations. The paired census, stellar-frame RAR and aperture resolution jobs use the verified endpoints of this interval.

Grammar jobs 1911604 and 1911605 passed on source revision 69a2b202723ef42a40cf6f864ebae97dacb3ce60. The staging test used example checkpoints and the verified executables and stellar-source tables. Both models carried four stellar records into the new interval. The ΛCDM fixture also carried one sink and 2,109 cloud records. Each model added one star matched to the birth ledger. The test rewrote the restart number, step cap and output scale factor. It checked both namelists, the fixed MPI domains, and rejection of an invalid AGN ledger or missing stellar birth record in the preceding intervals.

The dispatch test used example Slurm IDs and included a QUMOND checkpoint index one ahead of ΛCDM. It checked the binding of the two input checkpoints and the dependencies for the mass and gas measurements, RAR and resolution. The test jobs prepared inputs and checked fixtures. The production interval begins from the actual completed $z=14$ pair after reviewing the state of galaxy formation at that epoch.

    6cdda6e5faf3d524ae001bd8dcbaa84bda8809d0dbfd68b63c0291ee29f4bc5f  /gpfs/kjhan/RAR_QUMOND/analysis/g451_rank_epoch_1911604/staging.json
    d459994a3d5d2ab2fbbdc61db573b2d38ff1f7bddfe7b88dfad56dfa45af929e  /gpfs/kjhan/RAR_QUMOND/analysis/g451_forward_1911605/test.json
