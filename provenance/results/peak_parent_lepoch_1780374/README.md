# Positive internal energy over the full 28-step LCDM parent test

Grammar 1780374 repeated the uniform 256³ calculation with the same
initial files and namelist as 1780046. The only intended physics change
was a conservative blend of face fluxes when a directional test failed.
The endpoint has a = 0.02000715729523425. The 5.2 GiB snapshot stays in
/gpfs/kjhan/RAR_QUMOND/runs/peak_parent_lepoch_1780374/output_00001/.
The full artifact manifest was checked there. Use sha256sum --ignore-missing
-c artifacts.sha256 on this compact copy.

The [stage audit](../peak_limit_summary_1780502/) checks positivity and
the first kick budget. This result applies to one fixed periodic grid
with no refinement. It does not show that temperatures are accurate or
that the algorithm conserves flux at coarse-fine boundaries.
