# Coordinate precision for the SPARC pilot grid

Grammar 1775060 checked the Morton modules used by FFT build 1764118
against its object manifest. The current module reports 21 coordinate
bits. With nx = ny = nz = 1 the oct coordinates require L - 1 bits.
The probe skips levels beyond that capacity. The same bound appears in
morton_hash_rebuild and build_qumond_native_partition.

The other test compiled both Morton units from revision 9986169f with
-DMORTON128 and bounds checks against the original AMR parameter and
common modules. For each supported level from 20 through 24 the probe
checked six directions at 216 positions including periodic faces and
the high-bit transition. It verified grid centres, decoding, parent and
child operations, neighbour grid and parent cell indices, and deletion.
The original objects passed through L22. The wide objects passed through
L24. These sparse lookups do not test a populated AMR hierarchy.

For the 100 Mpc/h design in 1775022, L22 meets the eight-cell criterion
for the selected triplet intervals in all three galaxies. At the first
listed radii only DDO 154 meets that criterion with L22. NGC 2403 and
NGC 7793 would need L23 and L24. Use a clean MORTON128=1 build for that
test, including all module consumers. Preserve QUADHILBERT because the
restart extension also checks ndim*(nlevelmax+1) against digits(1.0_qdp).
Do not mix the test objects into an existing simulation. This result
does not validate restart, hydro, gravity convergence, or AMR interfaces.

Run `sha256sum -c artifacts.sha256` here. The full input manifests apply
in /gpfs/kjhan/RAR_QUMOND/analysis/peak_morton_1775060.
