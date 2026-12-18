# Conditional dwarf parent continuation to z=0

Grammar job 1779513 waits for the one-step timeout replay 1779473.
The replay itself requires the read-only checkpoint inspection 1779176
and a previously completed comparison fixture. If the original parent
1774170 has already reached verified z=0, the continuation writes a
no-op marker and performs no simulation. If the original parent times
out, 1779513 starts only after a complete checkpoint inventory and a
successful replay of the first restored coarse interval. It compares the
new continuation's first interval with the original parent again. The
job does not recover a cancellation, numerical failure or incomplete
checkpoint.

The continuation requests 24 CPU tasks with 16 GiB per CPU and a 48-hour
limit, without an exclusive or explicit node-count request. The MPI
fabric is `shm:ofi`. The actual input will be written only after the
predecessor checks succeed, at
`/gpfs/kjhan/RAR_QUMOND/runs/dwarf_z0_resume_1779513/effective.nml`.
The intended DMO settings preserve the verified parent's physics,
refinement, and FFT base solver. They use one scheduled output at
`aout=1.0`, `noutput=1`, `tout=1e100`, and
`foutput=fbackup=1000000000`. A Slurm USR1 warning can request one
additional recovery checkpoint. Each HDF5 output is estimated at
25.9--35 GB. The total output budget is 80 GiB and approximately
165 TiB was available at submission. The script checks the actual
namelist and free space before running, preserves all parent outputs,
and verifies particle identities and the final epoch on success.

The parent may need more than one continuation. This job will not
claim success without a complete redshift-zero output and the final
particle inventory. It is a DMO parent for target selection, not a
hydrodynamic galaxy, an RAR prediction, or a demonstrated million
high-resolution particles inside a galaxy. If the continuation is
needed, the current catalogue jobs still refer to 1774170. They must be
reconnected to the verified final output before target selection.
The pinned source revision is 5b55817930678cad561e77766a48f9cc189e00a0.
