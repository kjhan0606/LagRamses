# FFT communication in the QUMOND preconditioner

Grammar job 1895905 completed in 41 seconds on 30 December 2026. It tested the [composite solver](../../../patch/lagRamses/qumond_composite.f90) from revision 828d85c34. In MPI runs with the distributed FFT enabled, setting `RAR_QUMOND_SPARSE_FFT=1` sends the local contributions to each FFTW slab owner and returns the solution to the ranks that need it. A route includes all periodic interpolation neighbours and is rebuilt for each linear solve. Each owner adds contributions from split parents in source rank order. The default uses the original collectives. Both paths still check volume coverage on the full base grid at initialization.

## Frozen fields

The [test](../../tools/g451_fft_test.py) used two archived gas distributions. The first mesh has 1,016 leaves and an 8³ base. Three ranks split refined parents across domains and had unequal FFT slabs. The second mesh has 290,816 leaves and a 64³ base. Both meshes include periodic and coarse–fine interfaces. The [results](fields.json) compare the two potentials, phantom density and all three components of the final acceleration. At equal rank count every field matched byte for byte in these tests. The largest difference from a single-rank solution was 2.20 × 10⁻¹³ or less after dividing each maximum absolute difference by the corresponding maximum absolute reference value.

| Leaves | Ranks | Returned base values per inverse | Fraction of full return | Largest relative residual |
| ---: | ---: | ---: | ---: | ---: |
| 1,016 | 3 | 928 | 0.60417 | 1.37 × 10⁻¹¹ |
| 1,016 | 4 | 620 | 0.30274 | 1.37 × 10⁻¹¹ |
| 290,816 | 4 | 262,468 | 0.25031 | 4.30 × 10⁻¹¹ |

Counts include local deliveries. They exclude FFTW transposes, indices, the setup check and other solver communication. The largest case took 1.60 and 1.58 seconds on four ranks on one host. A single comparison at this size does not predict G451 wall time.

## Reproduction

The [batch script](job.sbatch) uses the same object files as the production G451 executable except for the tested solver. The fixed-epoch regression passed with preconditioning off and on. The linker warned about indirect Intel library dependencies when building with the runtime library path unset. Both regression executables ran with the Intel environment loaded. The hydrodynamic executable still requires its own restart and timing comparison.

Use `sha256sum --strict -c artifacts.sha256` here. [build.sha256](build.sha256) also records the binary digests on Grammar. After checking every hash, we removed only this test's generated input partitions, links and raw field arrays. The [cleanup manifest](cleanup.json) records those files. The upstream gas data and the G451 production state were unchanged.
