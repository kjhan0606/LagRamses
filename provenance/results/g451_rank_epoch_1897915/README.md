# G451 restart at redshift 29 with more MPI ranks

The [subsequent launch checks](../g451_z24_1898521/) add the planned namelist digest to the command line. See the [current allocation](../g451_z24_1898579/) for the revised QUMOND memory request.

Grammar job 1897915 tested the [input generator](../../tools/g451_rank_epoch.py) for the first interval after the reserved calculations. We chose redshift 24 as a provisional endpoint. The [tests](../../tools/test_g451_rank_epoch.py) used the real G451 executables and the two archived redshift 39 namelists. They generated small example headers and counters for later epochs. No MPI integration ran. The three namelists here illustrate the expected edits. The step numbers and file sizes in the examples do not predict the future outputs.

| Branch | MPI ranks | GiB per rank | Restart | Scheduled output |
| --- | ---: | ---: | ---: | ---: |
| [ΛCDM](l_direct.nml) | 8 → 32 | 8 | 00006 | 00007 |
| [QUMOND, direct](q_direct.nml) | 16 → 64 | 4 | 00006 | 00007 |
| [QUMOND, via redshift 34](q_split.nml) | 16 → 64 | 4 | 00007 | 00008 |

All three [cases](staging.json) scheduled one output at a = 0.04, with match_aout enabled, tout = 10¹⁰⁰ and foutput = fbackup = 10⁹. Each kept the original hydro physics and the cap of 512 additional steps. For ΛCDM, setting both local capacity overrides to zero lets the program divide the unchanged global capacities among 32 ranks. The generator rejected seven inconsistent inputs for each route.

The [launcher](../../tools/g451_resume.sbatch) accepts the new argument sequence `REV g451 --from-z29 PARENT_ID MODEL PARTNER_ID` for this interval. It selects the pinned reader from the native tests, sets `RAR_HDF5_PRESERVE_HILBERT=0` and uses the [rank-aware comparison](../g451_rank_overlap_1897830/). The QUMOND branch starts from a fixed expansion factor and uses the tested direct reader with the original runtime switches. The optional remapped initial guesses used in the direct approach to redshift 29 end there.

At [13:07 KST on 30 December 2026](slurm.psv), neither redshift 29 parent existed. No redshift 24 job was submitted. Before launch, check the 32-rank particle and field comparison, both actual parents and source populations, the measured update costs, memory, storage and the effective output schedules. The pre-stellar setup declines either parent with stellar or sink history. A zero current sink count alone cannot establish the absence of past black holes. The native QUMOND reader also checks the saved history. The existing queue continues to use its pinned revisions.

Verify this archive with `sha256sum --strict -c grammar.sha256`. The batch script checks the two builds before the tests and runs a Bash syntax check on the launcher. Full integration from a matched redshift 29 pair remains untested.
