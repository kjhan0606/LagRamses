# Do the initial G451 grids cover the halo progenitor?

The [collisionless parent](../g451_parent_mass_budget_1914351/resolution.json)
has 413, 1,045 and 1,341 particles inside R200c at redshifts 4, 1 and 0.
The original list of 2,015 parent cells includes all these particles at
redshifts 4 and 0. At redshift 1 it includes 1,039 of 1,045. The remaining
six may still lie within the padded initial region. The membership totals
alone cannot tell us where these particles lie relative to the rotation
measurements.

[Grammar job 1922204](submitted.psv) was pending at registration. It reads
the three archived parent outputs and the [four input masks](masks.sha256)
used by the matched [L12 and L13 readers](readers.txt). It writes no
snapshots or backups. We checked the stored batch script against c73b1196a
and ran the [four isolated tests](tests.txt).

The [analysis](../../tools/g451_parent_coverage.py) checks the halo counts
at each epoch. It measures radii from the archived HOP centres in the
periodic box. For each particle within twice R200c it uses the inferred
initial cell from mapping 1269366 and the translation used to generate
the G451 fields. All 2,015 traced cells must coincide with the MUSIC
input points and have complete coverage. The initial cell of a parent
particle has 4,096 children at level 12 and 32,768 at level 13.

The report distinguishes the first particle outside the trace from the
first with incomplete or absent mask coverage. It includes all six
redshift-one exceptions, the enclosed counts and marked volume fractions
at R200c and at nine radii from 0.25 to 20.87 proper kpc. A null first
radius means the search found no such particle within twice R200c.
The ID map comes from a numerical reconstruction. The test uses a single
collisionless trajectory for both masks. The evolved zooms still need
independent checks of their stellar centres, gas motion and coarse CDM
counts. A gap in an input mask alone cannot establish contamination.

The expected output is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_parent_coverage_1922204/coverage.json`.
