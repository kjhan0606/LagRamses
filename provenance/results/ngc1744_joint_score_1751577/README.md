# NGC 1744 exploratory score with two controls

Grammar 1751577 completed on grammar107 in 5 s at
33354840eaa9d34bd20beee933882403c2465aa8. The [runner](job.sbatch)
verified the sky, centre, and grid inputs and reproduced the original
[transfer table](../ngc1744_grid_transfer_1751545/transfer.json) byte for byte.
The [new score](joint.json) uses the original triplets and normalization.
The 24 QUMOND predictions must now lie above every nominal NFW prediction
and every empirical RAR prediction from the same set of 24 stellar maps.
We introduced the second control after inspecting the nominal forecasts.
The comparison uses no observed velocities.

For resolved stars the numerical gap lies between zero and 9.22e−18
km s⁻¹. The [rational check](../ngc1744_overlap_1751678/README.md)
establishes overlap directly for the archived decimal predictions.
For circular stars the nominal gap is 0.0287424 km s⁻¹. The threshold
of 0.1600031 km s⁻¹ gives minimum signed distances of 0.0143712,
0.0090158, and 0.0171995 km s⁻¹ on the base, fine, and wide grids.
Only four nominal reconstructions enter the extra grids. No expanded
halo sample, gas flows, or tracer uncertainty enters the new optimization.
The circular result cannot establish a signal for the resolved disc.

Run `sha256sum -c artifacts.sha256` here to check both outputs.
