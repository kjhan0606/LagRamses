# Candidate MPI layouts for G451

Grammar 1895964 read the two pre-stellar G451 checkpoints at z ≈ 58.832 in 73 seconds with one CPU. This [replay](../../tools/g451_layout.py) used the 25 cMpc/h box with a 256³ base grid and levels through 12 occupied. It wrote no restart or simulation output. The [repartitioner](../../tools/g451_repack.py) now uses 16-bit unsigned rank numbers for the base-cell lookup and the particle owners. Previously the script allowed at most 128 ranks. A one-byte entry would have wrapped owner 256 to zero if that limit alone had been raised.

We verified the original owners, independently recovered the [32-rank ΛCDM](../g451_repack_1895712/layout.json) and [64-rank QUMOND](../g451_repack_1895711/layout.json) counts at every level, and replayed the proposed 128, 256 and 512 rank layouts. The two old copies remain valid. The test matched every oct centre to its Hilbert interval. It assigned all 51,043,042 ΛCDM particles and confirmed the empty QUMOND list.

| Ranks | Peak / mean oct count, ΛCDM | Peak / mean oct count, QUMOND | Ranks with no level 12 octs, ΛCDM | Ranks with no level 12 octs, QUMOND | QUMOND inverse FFT return fraction |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 1.009 | 1.010 | 33 | 35 | 0.783% |
| 256 | 1.019 | 1.021 | 72 | 81 | 0.391% |
| 512 | 1.038 | 1.038 | 153 | 167 | 0.196% |

In every case twice the largest owned count fits within each configured grid and particle capacity. The [counts](capacities.json) exclude ghost storage, MPI buffers, FFT workspace and future refinement. Balancing all octs together still leaves many ranks without fine cells. At 512 ranks at least 256 ranks receive no input planes of a 256³ slab FFT. They can still perform other work. A 128-rank timing test is the next candidate once the smaller runs establish that the restart and the measured speed warrant it.

## Predicting the first QUMOND solve

The Hilbert cuts keep every level 8 cell and its descendants together. Each refined base cell contains leaves in all eight octants. Their interpolation stencils collectively require the parent and all 26 periodic neighbours. We counted each requested cell once per rank. The last column divides that count by the number of values that a full replication returns. It includes local deliveries and excludes the forward reduction, the FFT transposes and the geometry check. It does not measure network traffic or speed.

At the original 16-rank partition, the first solve in [1895955](../g451_fft_pair_1895955/README.md) should request 16,782,938 values per inverse, or 6.252% of the full return. The measured count can change after regridding. Time and numerical agreement on the full problem are still pending.

Check the archived output with `sha256sum --strict -c artifacts.sha256`.
