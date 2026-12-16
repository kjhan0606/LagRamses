# Same-node QUMOND interpolation-cache comparison

The uncached control ran on grammar089 with 16 MPI ranks in job
1764672. Job 1764623 used the cached interpolation on the same node
and with the same recorded placement, effective namelist, and Group
434 checkpoint. The summary records are byte identical. They include
Poisson residuals, iteration counts, volume-weighted RMS accelerations,
and gas mass, momentum, and energy. The jobs wrote no new snapshots.

The elapsed application time decreased from 1286.359 to 1230.284 s
with the cache, a 4.36 per cent reduction for the pair. The summed
FFT preconditioner time decreased from 535.702 to 476.524 s, an
11.05 per cent reduction. The profile sums phases on the slowest
rank of each solve. The two runs share the node and rank layout.
Concurrent node load was not measured, so the timing is a single
matched-hardware measurement.
