# LLF with minmod reconstruction

Grammar 1791330 changed only the Riemann solver relative to
[1791325](../peak_birth_release_1791325/). Both used four ranks,
the same gas, star and sink parameters, a 0.05 time step cap and no
pressure repair. The control again stopped at index 4. The internal
energy minimum on L6 was −3.021e−7 after the hydro update. Rank 2
reported four negative cells. Switching to LLF did not cure this
failure. Neither run reached the early refinement comparison.

The full run is in /gpfs/kjhan/RAR_QUMOND/runs/peak_birth_release_1791330.
