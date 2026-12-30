# G451 test of FFT communication during gas evolution

Grammar job 1895955 was submitted at 09:07 KST on 30 December 2026. Slurm's copy matched the [batch script](job.sbatch) from 78ef31ac9. The job was pending at submission. It has no effect on the production dependencies.

The [frozen field test](../g451_fft_check_1895905/README.md) reproduced all six solved quantities on two meshes. The next question is whether the exchange also works during regridding in G451 and improves wall time. Both arms restart the original 16-rank QUMOND output 00003 from 1804769. They run four updates of the same pre-stellar gas on the same allocation and binary. The full exchange runs first. The second run sets `RAR_QUMOND_SPARSE_FFT=1`. The [two input files](reference/effective.nml) agree exactly. The [policy](policy.txt) records the storage check and both absolute paths.

The [comparison](../../tools/g451_fft_pair.py) checks the original restart inventory, mesh sequence, solver residuals, mass, energy and momentum. It compares accelerations at identical sampled positions throughout the volume and within 2,015 initial parent cells. The code reports the elapsed time including startup, mean time for the last three updates and time in each part of GMRES. It counts base values requested by local stencils. These counts include requests that stay on the same rank. A single run order can favour the second startup through filesystem caching. A timing difference alone cannot establish numerical agreement.

Use `sha256sum --strict -c artifacts.sha256` to check the local record. The complete input and parent manifests refer to the directories on Grammar.
