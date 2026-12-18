# High-resolution CDM census qualification

Grammar 1779440 completed in three seconds with exit code 0 at revision
4c36809157d86ed53c3bbfe7c042c540d580c78d. Six tests passed, including
periodic geometry, particle mass classes, coarse-particle accounting,
initial-level conservation and the archived Group 434 reader fixture.
The tests verify that an arbitrary supplied mass cannot by itself
certify the one-million finest-CDM target. A consistent IC reader is
required, the snapshot matter and baryon densities must match the
reader, and the full domain counts must match the IC mass classes. The
calling workflow must independently verify the reader provenance and
checksums. The test rejects a mismatched baryon density and checks both
passing and failing thresholds on synthetic particles.

The returned aperture counts remain measurable when no IC reader is
provided, but the target qualification is unknown. The earlier
[general particle audit fix](../rar_particle_qualification_1779335/)
is distinct and applies to the unclassified total of stars and CDM.
The present test does not measure a formed galaxy, QUMOND stellar
origins, gas-cell resolution or force convergence at observed radii.

`inputs.sha256` refers to the full original job directory. The separate
`archived.sha256` covers the files copied into this compact archive.
