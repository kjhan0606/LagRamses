# One-step Group 434 restart with MPI FFT

Grammar job 1763876 replays checkpoint 1763642 with the MPI FFT
preconditioner. The execution uses the same namelist, 16 ranks,
and node grammar066 as the [replicated FFT replay](../qumond_g434_sources_1763643/README.md).
The link procedure changes only the QUMOND composite object
and reproduces the original reference executable byte for byte.
See the [build archive](../qumond_g434_fft_build_1763875/README.md).

The application took 1400.181 seconds, compared with 1726.034 seconds
for the replicated FFT replay. The elapsed time decreased by 18.88 per
cent in the matched pair. The two jobs agree in the reported
volume-weighted rms acceleration at every publication, the iteration
counts, the final scale factor, and the final gas mass. The largest
absolute difference between the reported relative Poisson residuals
is approximately 2.62e-16.

Both runs read the same checkpoint and write no new snapshots.
The comparison measures integrated force and runtime for one pair
of runs. It does not measure spatially resolved force errors or
provide a scaling curve.
