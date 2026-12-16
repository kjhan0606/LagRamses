# Resolution comparison for the reconstructed initial HJM wave phase

Grammar job 1766595_1 completed in 65 s with exit 0 using CPU build
1766507. The job applies the phase-only fine initialization to the
64 cubed base mesh, with the same fixed physical refinement patch,
two MPI ranks, coarse quantum pressure, and 13 accepted parent
intervals as both the lower-resolution control and the 128 cubed
phase-only repeat. The transverse boundary option remains off.
The lower-resolution run saved two snapshots and no backups.
Input and artifact checksums passed.

| Fine-side interface discrepancy | Base 64 original | Base 64 phase only | Base 128 original | Base 128 phase only |
| --- | ---: | ---: | ---: | ---: |
| Final force | 0.710177% | 0.616630% | 0.589317% | 0.173407% |
| Force change | 0.180735% | 0.033153% | 0.473721% | 0.008012% |
| Force change near the MPI split | 0.227600% | 0.046834% | 0.627115% | 0.013813% |

The normalization uses the final uniform 256 cubed force RMS in
each band. All forces are reconstructed on the common 128 cubed
mesh. The initial force is unchanged at each resolution. The
phase-only runs have a factor of 4.14 decrease in fine-interface
force-change error from base 64 to base 128. The original
initialization instead shows a larger discrepancy after refinement
for the same region. The maximum wave mass change in the 64 cubed
test is 7.22e-16 in code units. The 128 cubed results and the
separate density sensitivity are in fdm_hjm_seed_sampling_1766516.

Astra reviewed the controls. The first contrast tests phase
initialization at fixed density. The density contrast tests
density reconstruction conditional on the reconstructed phase.
The tests support the phase-only option in this fixed periodic
case and establish a contraction over two resolutions. They
leave asymptotic convergence and the accuracy for live galaxy
formation open. The phase option is explicitly selected in
the namelist rather than changing the distributed default.
