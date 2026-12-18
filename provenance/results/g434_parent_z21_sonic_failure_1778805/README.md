# QUMOND parent recovery from the z≈21 checkpoint

Grammar job 1778805 restarted the verified first-order LLF parent
checkpoint 1767929 at a = 0.0450788697, coarse step 810. The recovery
changed to the existing sound-speed-limited LLF reconstruction
(`slope_type=9`) and kept the timestep cap at 0.0425. The effective
input retained `pressure_fix=.false.` and the raw internal-energy gate.
The test requested 40 steps, no new snapshots and no backups.

The calculation failed after 6 min 57 s, during coarse step 832 at
a≈0.04714. The rank-6 log reports one cell with internal energy
−1.575×10⁻¹⁴ in code units after Godunov transport and synchronization.
The same value appears in the subsequent cooling diagnostic. The
QUMOND composite publication rejected the state and called MPI_Abort.
The previous first-order continuation failed during step 836 at
a≈0.04752. Changing the reconstruction after the z≈21 restart did
not resolve positivity for this continuation. The result does not
establish whether the changed reconstruction caused the earlier failure
or rule out other methods.

The output_00002 data file in the failed run is a symbolic link to the
verified 1767929 checkpoint. No new snapshot or backup was written.
Dependent z≈19 job 1778818 was automatically cancelled and did not
start. The source checkpoint and the other independent RAR jobs were
not changed. A matched numerical comparison remains necessary before
using the later parent for scientific target selection.

An earlier [old-state gravity-work replay](../qumond_split_old_work_1769238/)
had already crossed the same interval from the same checkpoint with
first-order LLF and no pressure rescue. That experiment passed the raw
positivity checks for 40 steps but did not write a checkpoint. The present
replay tested a different slope on the original update, but the earlier
successful path should have been identified before choosing another
recovery test. The old-state result is restricted to the uniform parent
and does not validate an adaptive high-order galaxy simulation.

`rank6_tail.txt`, `rank0_tail.txt`, the actual input and the Slurm receipt
are compact extracts. The full rank logs and original manifests remain in
`/gpfs/kjhan/RAR_QUMOND/runs/g434_parent_z21_sonic_gate_1778805`.
The result is a numerical failure, not a physical instability measurement
or a galaxy-formation prediction.
