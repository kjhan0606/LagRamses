# Initial point export across parent resolutions

Grammar 1755140 ran revision 940ffcb. The 256³ shortlist and both
MUSIC input lists match the [Group 434 and 451 archive](../lcdm_photometric_zoom_1578501/README.md)
byte for byte. For a synthetic 512³ lattice we mapped each old cell to
its child with offsets (1,0,1), encoded and decoded one-based IDs and
checked the exported centres exactly. The maximum coordinate indices
were 510 and 503, beyond the uint8 range. Invalid IDs were rejected.
[Measured checks](report.txt)

The 512³ tracing path takes the GRAFIC ic_particle_ids file and its
[audit](../dwarf_ids_1755054/README.md) in the two former map positions.
Use --dwarf followed by the ranked CSV and galaxy name. The parent
summary must include particle_count and id_source_sha256 from the
verified simulation inputs. The trace checks the import marker,
snapshot permutation and HOP row order. The test here exercises the
exporter, not a completed dwarf simulation or a measured halo selection.
