# Group 434 hydrodynamic zooms through redshift 39

Groups 434 and 451 are two targets selected using the NGC 2403 photometric constraint. To compare their gas at a common expansion factor, we extended the existing Group 434 job chain. The two runs use the Group 434 initial conditions, restart files, baryonic physics and model-specific executables. The Group 451 chain is independent. No output from the new Group 434 jobs was available at submission.

| Stage | QUMOND | Lambda CDM | Stopping condition |
| --- | ---: | ---: | --- |
| Fourth checkpoint | 1804924 | 1804925 | QUMOND step 621, then Lambda CDM at the measured scale factor |
| Fifth checkpoint | 1804926 | 1804927 | Both models independently reach a = 0.025 |
| Inventory | 1804929 | 1804929 | Read the two matched pairs after both final checkpoints pass validation |

The first pair continues jobs 1804800 and 1804801. QUMOND uses 16 CPU ranks and 320 GiB, and Lambda CDM uses eight CPU ranks and 256 GiB. Each evolution job has a 46-hour wall limit. Each writes one new checkpoint and zero backups. At step 621 the QUMOND schedule uses noutput=1, aout=1.1, and foutput=621. The corresponding Lambda CDM schedule sets aout to the actual QUMOND epoch. Both final jobs set noutput=1, aout=0.025, and match_aout=true. All use tout=1e100 and fbackup=1e9. The nonperiodic branches use foutput=1e9.

The initial size estimates are 15.75 GiB per QUMOND checkpoint and 24.82 GiB per Lambda CDM checkpoint, or about 81 GiB across the four evolution jobs. The science runs prepare their effective.nml files under /gpfs/kjhan/RAR_QUMOND/runs/g434_{step621,z39}_{q,l}_<job>. Each checks the available space against the preceding native file before starting. Total free space was 62.43 TB before submission.

The analysis reports proper elapsed time since z = 99 for each background, gas and stellar masses in the box, gas mass traced by the passive scalar, and maximum hydrogen number density in the tagged gas. Both final outputs must match a = 0.025. These masses do not identify bound galaxies. The two models differ in their expansion history and initial perturbations as well as gravity.

The on-controller scripts matched the pinned revisions byte for byte. See the [G434 input and size check](../g434_extend_check_1804791/README.md) and the scheduler records in this directory.
