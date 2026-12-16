# Covered-cell initialization on an occupied FDM AMR patch

Grammar 1765770 used the isolated CPU build 1765768 of `e7cf560e`.
Both the all-wave and L6 HJM with L7 wave cases completed four coarse
steps on the same partially refined geometry with 4096 L7 octs. The
prior all-wave run stopped at the first base FFT reflux. Supplying
covered parent cells with the base GRAFIC density and phase removed
that failure in this fixture. The input and output manifests passed.
The job wrote no snapshots or backups.

The [clock report](clock.json) still finds eight interval mismatches in
each case. On the first step FDM requested zero duration at both levels
while gas advanced by 0.0555623 code time units. At the four-step
endpoint the two elapsed intervals were 0.1664264 for FDM and 0.2217287
for gas. The difference persists after the initialization change and
requires the separate accepted-step repair. This run exercises the
serial initializer. It does not measure interface transport accuracy.
