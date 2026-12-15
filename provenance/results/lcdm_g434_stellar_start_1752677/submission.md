# Pre-collapse mass conservation check for Group 434

Grammar accepted job 1752677 with afterok:1752536 and cancellation on
an invalid dependency. It requests eight CPU ranks, 256 GiB and two
hours. The pinned runner is 0b2c54c015b642b54634839007e302c1a15b8496
with --three and build 1752438. The pre-submission free space was
191796797767680 bytes. This record documents submission only.

The planned deck is
/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_stellar_start_1752677/zoom/effective.nml
with SHA-256 3445ceb23da26b672cc0a33cf30c798f5a14e2dc4adb158986087caf673e29ab.
Staging must verify the actual bytes and the predecessor manifests.
The only intended deck change is nstepmax=3. No restart is available,
so the comparison repeats the first step from z=99. Output remains
noutput=1, aout=1.1, tout=1e100 and foutput=fbackup=1000000000.
No full dumps or backups are scheduled, for zero expected dump bytes.

RAMSES sets mcons=0 when first storing mass_tot_0. Compare gas, H,
He, mask and DM separately at synchronized base cooling boundaries
relative to the first completed update. The pre-transport inventory
still mixes different gas epochs. Track ancestor visits separately
from distinct particle slots. This diagnostic requires a fresh review
if L13 populates or the first star forms. Neither outcome alone is a
physical failure. The 1e-8 relative drift cut is a numerical check for
this short pre-collapse interval, not a galaxy-formation calibration.
