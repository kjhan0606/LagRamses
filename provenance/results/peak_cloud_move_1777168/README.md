# Moving stars at the original imposed velocity

The four-rank test added (0.2,0.4,0) in code units to stellar velocities
at index 5 and forced coarsening from index 4. This velocity change
is a transport stress test. It is not a cosmological velocity prediction.
Both runs used LLF, stellar enrichment and cooling. Sinks and AGN were
off at L5 because the Bondi sampling sphere exceeded the allowed size.
The pressure fix was off.

The baseline run 1777153 stopped at index 16. Rank 3 (rank_2.log)
reported a minimum internal energy of -1.410e-7 in one L4 cell after
the Godunov update and synchronization. This was already negative
before the following cooling diagnostic. The solver rejected that state.
The log localizes the first observed failure but does not isolate a flux
or a single operation responsible for it.

The only namelist change for 1777168 was slope_type=9, limiting the
velocity slopes by the sound speed. It ran 50 steps. All 33 stars
crossed both an MPI interface and a periodic boundary, with 34 total
owner changes. The largest normalized remapping error was 6.10e-16 or
less and the maximum elliptic residual was below 1e-9. The run used
no pressure repair. These results do not demonstrate that the limiter
guarantees positivity, or that it preserves a resolved disc or the RAR.
No production namelist was changed. The raw motion tables are in
/gpfs/kjhan/RAR_QUMOND/runs/peak_cloud_limited_v1 on Grammar.
