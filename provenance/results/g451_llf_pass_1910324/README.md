# The G451 QUMOND zoom passes the earlier hydrodynamic failure

Grammar job 1910324 completed step 650 at redshift 47.066086.
The two HLLC integrations completed step 648 before the next
gas update failed with nonpositive internal energy. The new
integration uses LLF fluxes and sound-speed-limited minmod slopes.
The pressure correction is disabled. The prior failures and
the restart settings are described in the [recovery record](../g451_recovery_overlap_1910320/README.md).

The largest recorded relative Poisson residual over steps
646 through 649 is 9.33 × 10⁻¹⁰. The largest fractional
gas mass deviation from the first completed update is
2.00 × 10⁻¹⁴. The last eight updates through step 650
averaged 145.51 seconds each. The checkpoint at redshift 48.982113
remains the latest common output. The evolving QUMOND inventory
at step 650 counts zero stars and zero black holes.

The ΛCDM job 1804895 and the QUMOND job 1910324 continue to the
scheduled redshift 39 output. At the measured rates the common
output is expected around 00:25 KST on 1 January 2027. Both
snapshots must pass the paired analysis before the RAR and
mass-resolution calculations start.

The [measurement script](measure.py) extracts the history
through the wall-clock marker of the requested completed step.
The [result](step650.json) gives the byte count and SHA-256 digest
of that prefix of the rank-zero log. Later writes append to the
source log without changing the recorded prefix.
