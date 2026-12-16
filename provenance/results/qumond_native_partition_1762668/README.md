# Composite QUMOND stencil on the native RAMSES partition

Grammar job 1762668 starts the archived 64 cubed gas initial conditions
with their prescribed refined cube. The test applies the same periodic
translation to the density, velocity, temperature and refinement maps.
The translation places the upper faces of the refined region on the
midplanes of the periodic domain. RAMSES performs its normal initial mesh
construction, domain decomposition and ghost exchange. The audit begins
after the Morton tables are rebuilt and stops before the first evolution step.

The one, three and four rank runs give 290816 owned leaves and 874752
physical subfaces. The three and four rank runs each contain 2048
coarse-fine subfaces shared by ranks. They also contain 8160 and 8192
shared periodic subfaces, respectively. The volume integrals of the squared
Laplacian, gradient and phantom density for a prescribed potential change
by less than 5 × 10⁻¹⁴ between partitions. The signed Laplacian and
phantom density integrals vanish to roundoff.

The unshifted calculations exercised rank boundaries and periodic faces.
Their refinement boundaries remained within individual ranks. The
unshifted comparison is included so the effect of the periodic translation
on the exercise of coarse-fine interfaces can be checked.

The test builds the distributed stencil from the native AMR ownership and
reception lists. It computes the operators at one epoch. The
[replay of both Poisson solves](../qumond_mpi_solve_1762645/README.md)
uses the archived, evolved density and a separate partition driver.
The tests do not publish the distributed force to the advancing hydro
calculation. The full records and hash checks remain at
/gpfs/kjhan/RAR_QUMOND/analysis/qumond_native_partition_1762668.
