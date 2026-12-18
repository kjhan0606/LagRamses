# Restart across Morton key widths

Grammar 1775174 ran the clean 128-bit build 1775113 with four MPI ranks
using an independent copy of step 4 from 1763964. The run ended at
step 9 and wrote one new step-8 HDF5 snapshot (44,313,744 bytes).
The reference is step 8 of the earlier uninterrupted 64-bit integration.
Saved Hilbert ownership, the epoch, AMR grid coordinates and child flags
agree. At populated gravity levels 3 through 5, the largest normalized
differences were 2.86e-13 for the potential and 6.33e-13 for a force
component. We divided each maximum absolute discrepancy by the maximum
absolute reference value for that level and field, with a 1e-30 floor.

The maximum normalized hydro difference was 3.74e-9. There were 320
stars and one black hole at restart, and 643 stars at the comparison
epoch. The maximum stellar difference was 6.26e-11. Accreted mass and
AGN heating were nonzero and agreed within the 5e-8 tolerance.
The JSON summary of hydro, tracer, particle and feedback checks was
byte-identical to the earlier restart summary. This comparison concerns
a small zoom-tracer fixture with cooling and enrichment. It does not
demonstrate a populated L23 or L24 restart or absolute force accuracy.

Run `sha256sum -c compact.sha256` here. Full records and the snapshot
are in /gpfs/kjhan/RAR_QUMOND/runs/peak_wide_resume_b1775113.
