# Same-state transport test on the unrefined QUMOND parent

Grammar 1774227 used build 1774224. Two steps matched the global summaries
from 1772901 within the checks in peak_parent_hllc_gate.py. The tracked
cell on solver rank 13 (local index 397413) reproduced all five updated
conserved variables within relative tolerance 2e-14. The two steps had no
negative thermal energies, floor crossings, snapshots or backups.

Each list in flux.json gives the post-transport thermal energy density in
code units at fractions 1, 1/2, 1/4, 1/8 and 1/16 of the current time step.
Rows use HLLC with slope_type 2, 1 or 0, LLF with zero slopes, or HLLC
with slope_type 2 and no gravity in the predictor. Each trial starts from
the same stencil. Only the original solver updates the actual state.
This check does not establish convergence or positivity at later times.

The complete manifests were checked in the Grammar run directory.
The archive omits the executable, reference inputs and full rank logs.
