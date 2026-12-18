# Baryon-only gravity comparison at z = 85.8723

Grammar job 1778758 completed in 58 seconds using revision 1c782826.
It compared QUMOND checkpoint 1765622 with Newtonian checkpoint 1766352.
Both use the same baryon initial fields, background, physical modules,
and effective settings apart from gravity and output/restart controls.
The calculation projects the AMR leaf fields onto the common level-8
parent mesh before measuring the 15,116 cells in the original region.
The two snapshots have the same scale factor and coarse step 72.

The selected-region QUMOND and Newtonian gas masses are respectively
0.00090029220 and 0.00090058957 in code units. Their volume-weighted
parent-cell RMS peculiar speeds are 0.71767 and 0.05183 km/s. The RMS
difference between the velocity fields is 0.66643 km/s before subtracting
each regional mean. The centered velocity correlation is 0.98048.
These measurements concern early gas in an LCDM-selected region. They
are not a galaxy rotation curve or RAR, and they do not compare QUMOND
with LCDM, which includes a CDM component.

The region and phenomenological baryon-only GR seed were fixed before
the comparison. Parent-cell averaging discards subcell variation, and
the result does not establish spatial or temporal force convergence.
Different refinement histories and the QUMOND AMR boundary limitation
remain relevant. The source job verified the snapshots and input
manifests; the full source data remain in the original Grammar runs.
`fields.json` and the compact manifests preserve the measured quantities.
Job 1778760 repeats the same analysis at the later target only if both
this analysis and Newtonian continuation 1778751 succeed and the actual
snapshot epochs agree.
