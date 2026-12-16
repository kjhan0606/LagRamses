# Radiative HLLC gas on the distributed QUMOND hierarchy

Grammar job 1762820 evolved gas from redshift 49 for two coarse steps
on one and four CPU ranks. It used HLLC, the original heating and
cooling operator, a 64 cubed base mesh, and one refined level. The
initial conditions use the periodic translation from the
[native hierarchy test](../qumond_native_partition_1762668/README.md).
The refinement map stays fixed in this comparison.

Both runs advance the same 290816 leaves. The maximum relative difference
in the volume-weighted rms force is 4.22 × 10⁻¹⁵. The largest true relative
Poisson residual is 6.72 × 10⁻¹⁰. The audit also compares the gas
inventories after the thermal update at both levels in each step.
The compiled binary comes from the
[MPI evolution and regrid test](../qumond_mpi_evolution_1762774/README.md).
The base-grid FFT correction is replicated across ranks.

The run produced zero simulation snapshots and backups. The archived
logs and effective namelists describe both decompositions. The original
run and full manifests are in
\`/gpfs/kjhan/RAR_QUMOND/runs/qumond_mpi_radiative_1762820\`.
