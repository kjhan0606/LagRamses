# Integrated adaptive MPI FFT checkpoint replay

Grammar job 1764124 used the combined executable from
[build 1764118](../qumond_g434_fft_1764118/README.md) on four CPU ranks.
The gas and stellar calculation began with 1016 leaves and reached
1051 leaves. The uninterrupted and restarted calculations reproduced
the same post-checkpoint refinement changes. The largest reported
relative difference in a gas field was 3.74e-9. The largest
reported stellar difference was 6.26e-11. The zoom tracer and finite
black-hole accretion/feedback were active. The application wrote
three small HDF5 verification dumps and no backup.
