# NGC 1744 transfer to the fine and wide grids

Grammar 1751545 completed on grammar107 in 5 s at revision
741a1885eb2878413bae22c34af7b1a7d271d4cf. The [runner](job.sbatch)
checked the input manifests for the centre, grid, and sky sweeps.
The repeated nominal prediction table and the ray mismatches matched
before applying the fixed weights.

The [result](transfer.json) preserves the original projected score
thresholds and rotation signs across four nominal stellar cases and
two additional grids. The joint per-sample limits for the unrestricted
comparison are 0.08933 km s⁻¹ for resolved stars and 0.15393 km s⁻¹
for circular stars. The matched comparisons supply no score on the
original grid. The two extra tests vary numerical settings only at the
nominal sky and mask fill. No measured velocities were used.

Run `sha256sum -c artifacts.sha256` to verify the archived result.
