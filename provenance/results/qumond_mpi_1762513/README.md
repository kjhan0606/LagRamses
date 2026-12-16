# MPI QUMOND operators on frozen AMR meshes

Grammar job 1762513 used the native composite operator at source revision
`bfbfe0acd35c9f29e6203a4ee523f24746ea0d54`. It ran with one, two, and
four ranks on the same hierarchy. The Python driver assigned whole leaf cells
to slabs and represented a face crossing a rank boundary on both owning ranks.
The reported defects are volume-integrated residuals divided by the integral
of the absolute cell contributions.

The smaller mesh came from a native three-level cosmological gas run. We
solved both Poisson equations for 1016 leaves with an external acceleration
of about half the MOND acceleration scale along the second axis. The
largest change across decompositions, normalized by the peak of the
corresponding field, was 8.78 × 10⁻¹². The true residual of each solve
was below 10⁻¹⁰.

The larger test used the last archived hierarchy of the 64 cubed calculation
with heating and cooling. It evaluated the operators for a prescribed
potential on 290816 leaves and 874752 faces. The Laplacian, reconstructed
gradient, and phantom density agreed bit for bit across decompositions.
The four-rank partition put 17152 faces on rank boundaries, including
1024 coarse-fine subfaces and 4096 periodic faces. The largest integrated
defect was 2.70 × 10⁻¹⁶.

The MPI test compiles the same operators used by lagRamses. A separate
driver provides the hierarchy and domain decomposition. The test gives
no time integration, native distributed hierarchy construction, or adaptive
force publication. The full Poisson solves on the larger mesh use a separate
job and the original density.

The jobs and their compact measurements are in this directory. The complete
input and output manifests refer to the Grammar run at
`/gpfs/kjhan/RAR_QUMOND/analysis/qumond_mpi_1762513`. No simulation
snapshots were generated. The first attempt found an Intel MPI interface
error. The second partition failed to put a coarse-fine face on a rank
boundary. The successful attempt corrected both issues.
