# Clean wide-key CPU executable

Grammar 1775113 built revision a8b242a9 from tracked source in 186 s.
The earlier export 1775101 stopped before compilation on an absent
optional directory. This build starts with no object or module files.
The solver is at /gpfs/kjhan/RAR_QUMOND/builds/peak_morton_1775113/source/bin/ramses_final3d.
The full manifests apply from the parent build directory. Run
`sha256sum -c compact.sha256` here for the copied records.

The linked modules report 42 bits per Morton coordinate and 113 binary
significand digits for Hilbert keys. The sparse neighbour check passed
1296 cases per level at L20 through L24. The fixed-epoch tests use
small hierarchies in a separate fixture, not a populated L24 mesh.
They exercise both FFT preconditioner settings. At a = 0.02 with the
preconditioner enabled, doubling the linear resolution of the compact
three-level source reduced relative rms QUMOND force errors from
47.28% to 11.20% and from 13.50% to 5.14% across the two interfaces.
These are volume-weighted errors in cells adjoining each interface.
They cannot serve as error bars on observed galaxy rotation curves.

The build does not establish MPI restart or time evolution at L23 or
L24. No science run has switched executables. No IC or simulation
snapshot was generated.
