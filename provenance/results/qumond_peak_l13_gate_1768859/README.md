# Independent QUMOND L13 first-step failure

Grammar job 1768859 ended FAILED after 31 min 29 s. The baryon-only,
GR-derived phenomenological cosmological IC from job 1768731 was read and
initialized with 47,600,715 active leaves. Both field solves converged at
initial time and at the end of the first interval of 0.01 supercomoving time
units. Final Newtonian and QUMOND relative residuals were 9.6741e-10 and
9.7038e-10. The logged gas mass was 1.00000002425614 at the end of the
interval, before the adaptive remap. The native endpoint then aborted at
`gas mass changed during regrid` (relative tolerance 1e-12).

The log did not print the before and after masses from the failing remap.
The observed failure therefore cannot yet distinguish numerical reduction
roundoff from a mass change in the adaptive mesh. The four-step checkpoint
job 1769069 cannot be released from this failed first-step check. No numbered
simulation outputs or backups were created by 1768859.

The diagnostic patch and runner in `provenance/tools/` use the exact frozen
donor executable's source and unchanged input deck in a separate directory.
The patch adds per-level independent active leaf counts and extended-precision
mass sums before remapping, after each refinement pass and after restriction.
It also prints the original before/after inventory and conservation error before
the original rejection. No thresholds or gas update equations are changed.
