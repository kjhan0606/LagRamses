# Calibrated L14 restart with sequential black hole seeding enabled

Grammar 1790266 restored the mode-127 step-eight checkpoint of 1782687.
The original writer used 1782656. Reader 1782859 adds a guard for the
width assigned to each gravity source. The trusted writer manifest binds
the initial input hashes and the full output hashes. The original
script and rank-zero model records give a comoving top-hat width of
0.0001220703125 box lengths for both stars and sinks. Both present and
historical counts were zero. The reader logged the matching snapshot
digest and checked widths on all 16 ranks.

The next interval matched the uninterrupted writer over 47,607,589 leaf
cells. The initial and final relative differences in acceleration RMS
were +2.13e-14 and −2.60e-14. The largest relative inventory difference
was 7.80e-11 or less. The maximum reported gravity residual was 9.52e-10.
No new snapshot or backup was written. The input, log and artifact
manifests passed on GPFS. The artifact manifest passes in this archive.

The step compares global observables on one node before any star or
black hole forms. It cannot verify the spatial distribution of the
force error, simultaneous births, or a populated legacy import. The
independent [small-box test](../astra_cloud_identity_1782902/) covers
two existing sinks with modern metadata. Source mode 63 remains
incompatible with a mode-127 restart. The [production planning note](../../paired_zoom_candidates_2026-12-20.md)
identifies the two separate branches and the next candidate.
