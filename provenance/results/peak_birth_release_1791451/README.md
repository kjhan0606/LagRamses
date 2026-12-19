# Lowering the birth threshold by one refinement level

Grammar 1791451 used 8a9fef67 and the c457998a MPI binary. We ran the
same [160-step pair](../peak_birth_release_1791360/) with a minimum
birth level of six and enabled the stellar site log. The binary,
initial conditions, stellar yields and time intervals agree with that
pair. Both branches reached a = 0.02025365478. This is a synthetic,
dense gas test of the baryon-only QUMOND code. It has no CDM.

When the cooling rule kept the mesh at L6, 66 stellar particles formed
on L6. Allowing L7 produced 69 stars, all on L7. The first stellar
birth in each case had step index 1. Neither case formed a black hole.
The runtime log contained no samples above the stellar density cut for
the eligible levels. This gives no measurement of the velocity dispersion
in lower-density regions.

Mass drift was at most 2.0e−15 in box units, the largest relative
Poisson residual was below 1e−9, and the remap discrepancies were below
3.1e−16. The two outputs together occupy 89,118,684 bytes for the HDF5
data files. No backup was written. The full data remain in
`/gpfs/kjhan/RAR_QUMOND/runs/peak_birth_release_1791451`.
Verify the small archive with `sha256sum --strict -c artifacts.sha256`.
