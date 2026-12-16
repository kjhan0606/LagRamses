# Newtonian Group 434 checkpoint restart preflight

Grammar 1766351 completed with exit 0 in 15 minutes 33 seconds.
The 16-rank executable restored the baryon-only Newtonian
checkpoint saved by job 1765503, using its existing Hilbert
ownership. The restart recovered all 72,006,460 AMR leaves,
and the published RMS force differed from the saved value by
1.62e-13 in relative magnitude. The rebuilt force required
150 Newtonian iterations and reached a relative residual of
9.94e-10. There were zero QUMOND iterations.

One synchronized 0.085 step advanced coarse step 24 to 25 and
the scale factor from 0.01046884562391525 to 0.01048911493738022.
The final Newtonian solve required 95 iterations and reached
9.85e-10. The leaf count stayed fixed, stars and sinks remained
zero, and the gas mass was 1.00000002426078 in code units.
The original run passed its input, parent and artifact manifests.
The only snapshot in the preflight directory was the read-only
link to the input. No new snapshots or backups were written.

The successful exit releases the continuation job 1766352 through
coarse step 72. The queue reported the dependency satisfied after
the test. Jobs 1766353 and 1766367 are registered for the
three-history density and the same-leaf fixed-gravity comparisons.
