# QUMOND force replay from the evolved gas density

Grammar job 1762645 reconstructed the frozen hierarchy at the end of the
64 cubed HLLC calculation with radiative heating. The hierarchy has 290816
leaves. The replay used the archived density and expansion factor. It
removed the constant Poisson source on the periodic domain. The trial
potential for each solve started at zero.

Both decompositions needed 474 Newtonian iterations and 488 QUMOND
iterations. The relative true residuals were below 10⁻¹⁰. With four ranks
the maximum change in any solved component was 6.04 × 10⁻¹⁴ of the peak
of the corresponding field. The QUMOND acceleration RMS from the replay
differs from the original lagRamses publication by 2.20 × 10⁻¹¹ of the
original value. The RMS is weighted by leaf volume.

The first job completed both solves but failed the original-publication
check. Its fixture converted the MOND acceleration with an erroneous
factor of 100. The second job uses separate cgs length and time units
matching lagRamses. The original simulation and its recorded acceleration
were untouched.

An external driver supplies the frozen hierarchy and its decomposition
to the compiled MPI solver. The [native decomposition test](../qumond_native_partition_1762668/README.md)
isolates the connection to the live AMR hierarchy. The replay produces
no hydrodynamic evolution. The raw binary files and full checksums
remain at /gpfs/kjhan/RAR_QUMOND/analysis/qumond_mpi_solve_1762645.
