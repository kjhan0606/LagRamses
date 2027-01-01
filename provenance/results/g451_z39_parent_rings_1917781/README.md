# G451 QUMOND gravity before stellar birth at two epochs

The saved native acceleration points outward at both gas peaks at
redshifts 48.982 and 39. In the region dominated by the G451 tracer,
the magnitude falls by 24 to 43 per cent between the two epochs
over the resolved radii of one to eight proper kpc. At the peak
of the full selection it changes by −2 to +7 per cent over the
same radii. The two outputs lie 48.93 Myr apart in the QUMOND
background. The [native ring table](native_rings.json) uses gas
frames measured independently at each epoch.

At the tracer peak, the outward magnitude rises from 0.026–0.028
to 0.031–0.039 in units of the local expansion scale H²R. It
rises from 0.027–0.029 to 0.054–0.058 at the full-selection peak
over the same radii. The same comparison in SI units shows the
change in the physical force. The difference between the two
normalizations reflects the declining Hubble parameter.

Grammar job 1917781 applies the [full periodic calculation](../g451_parent_rings_1916772/)
to the [verified redshift-39 snapshot](../g451_z39_validation_1910324/).
It uses the same comoving source-window widths and the same
proper radii. It computes the interior, exterior and nonlinear
terms on the 256³ and 512³ meshes. It also samples the full field
at the older comoving centre and axis. That measurement separates
a change in the field around the earlier site from the effect of
moving the centre or changing the ring axis. In each case the
accelerations describe the gas before stellar birth.

The allocation requests two CPUs, 32 GiB and at most 30 minutes.
It reads a verified snapshot and writes compact measurements
with zero new simulation snapshots and zero backups. The
batch script stored by Slurm matched the staged script.
[Preflight](preflight.txt) and [job ID](job-id).
