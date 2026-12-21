# Group 451 through QUMOND step 621

Grammar 1804829 checked the restart settings for the 25 cMpc/h zoom.
The control used illustrative step counts and existing files for size
estimates. It checked that the ΛCDM branch rejects the old QUMOND epoch.
The two new decks change only the restart index, step limit and output
time or frequency. The test generated no new hydrodynamic output.

Grammar 1804835 waits for the QUMOND and ΛCDM outputs from 1804769
and 1804770. It starts from output 00003 and writes output 00004 at
QUMOND step 621. Grammar 1804836 waits for 1804770 and 1804835 and uses
the measured expansion factor from 1804835. The launch scripts check
the saved mass inventories across each restart and the expansion factors
at the beginning and end of the matched interval. Both runs use the
validated runtime and binaries of their respective parents.

Each branch has noutput=1, tout=1e100 and fbackup=1000000000. The QUMOND
run sets foutput=621 and aout=1.1. The ΛCDM run sets foutput=1000000000
and match_aout=true. The effective inputs will be recorded at
`/gpfs/kjhan/RAR_QUMOND/runs/g451_step621_q_1804835/effective.nml` and
`/gpfs/kjhan/RAR_QUMOND/runs/g451_step621_l_1804836/effective.nml`.
The planning estimates are 10.1 and 16.0 GiB for the two new snapshots.
About 62.5 TB were free during the control. The runner checks space
again against the actual preceding file size before launch.

The continuum expansion calculation places step 621 at a = 0.02000708
if all steps reach the cap. Shorter steps can leave the simulation at
higher redshift. Use the saved expansion factor in scientific comparisons.
The snapshots cover early gas evolution. The galaxy comparison requires
continued integration and resolved stellar systems.

## Comparing mass at the four epochs

The first mass conversion (1804848) assumed a width of exactly 100 cMpc/h
for the separate validation box. The native velocity check caught the
difference from the HDF5 width of 99.99999934360385 cMpc/h. The corrected
version reads the width in each header and checks the nominal box size
independently. Grammar 1804857 passed on the two archived checkpoints.
At z = 84.471 the whole-box gas mass ratio QUMOND/ΛCDM was 1.00000002426.
The passive tracer gave 0.98895. The tracer follows gas marked by the
initial refinement mask, which covers a larger region than the target.
Neither box had formed stars. The time elapsed since z = 99 was 11.573 Myr
in the baryonic background and 4.578 Myr in ΛCDM. This difference matters
for cooling and stellar evolution at fixed redshift.

Job 1804861 waits for both last outputs and reads all four pairs from the
25 cMpc/h Group 451 zoom. It will report whole-box gas and stellar masses,
gas carrying the passive tracer, peak hydrogen density and proper time.
The script reads checkpoint headers and measured inventories only.
See [test results](mass_control/result.json) and [Slurm records](submissions.txt).
