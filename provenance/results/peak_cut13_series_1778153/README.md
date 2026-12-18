# Paired baryon-only evolutions at L13

Grammar 1778153 (QUMOND) and [1778154](../peak_cut13_series_1778154/)
(Newtonian control) used the same gas initial conditions, executable and
time steps. Only use_mond differs in the effective namelists. The two
runs took nine steps of 0.0425 in code time. Each wrote a single snapshot
at step eight, a = 0.01007596192292711. The manifests point to the full
outputs on Grammar. The repository includes the diagnostic records only.

Each snapshot contains 20,822,628 leaves across the hierarchy.
The largest recorded QUMOND solver residual was 9.946e-10 or less.
The checks cover cooling on levels 8–13 and the gas and tracer inventories.
Neither run formed stars or sink particles. The L13 and L14 QUMOND
volume rms accelerations are close (6.347696336 and 6.347696338
times 10⁻⁷ in code units). Local increments can be much more sensitive
to resolution. The global statistic alone cannot certify a resolved force.

The gas-only control isolates the response to the gravity solver for
these initial conditions. The [initial contrast](../peak_initial_gas_match_1777820/)
differs in the LCDM comparison. No run here uses a relativistic MOND
transfer function or follows a galaxy to the present day.
