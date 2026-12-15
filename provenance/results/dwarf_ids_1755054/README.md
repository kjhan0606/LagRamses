# Explicit initial lattice coordinates for the 512³ dwarf parent

Grammar 1755054 (ef9e07e) wrote a separate 1,073,745,976 byte GRAFIC ID
field. The original seven fields from [1754998](../dwarf_parent_ic_1754998/README.md)
remain unchanged. The new directory links them alongside the signed int64
ID planes. The full file is retained on Grammar in
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/dwarf_ids_1755054/ic/ic_particle_ids`.

For integer coordinates from 0 to 511, ID = 1 + x + 512(y + 512z).
The [round trip](audit.json) checked all 134,217,728 entries after writing,
including record markers, orientation and the extended header.
The inverse is in [rar_dwarf_ids.py](../../tools/rar_dwarf_ids.py).
Use cell centres (index + 0.5)/512 before displacements.

Without this file, the current GRAFIC reader assigns IDs after distributing
particles among ranks. That order need not correspond to lattice coordinates.
The file check alone does not establish transport through MPI or the final
snapshot. Check the explicit ID import marker in the MPI run and verify the
complete permutation and association with initial positions before tracing.
