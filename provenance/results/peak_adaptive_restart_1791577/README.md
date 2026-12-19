# Restart level for adaptive ΛCDM zooms

A fresh cosmological run sets nlevelmax_part in init_cosmo. A restart
skips that call. The cooling restriction uses the initial level even
when the current mesh extends beyond it. The QUMOND header already
stores this value. The adaptive ΛCDM reader now recovers the initial
level from the GRAFIC paths after read_params shifts them to their
actual levels. It checks the stored value of mass_sph against
(Ωb / Ωm) × 8⁻ᴸ, with L the finest initial level, and rejects a level
above the saved limit. The check uses relative tolerance 10⁻⁷.
It requires no additional field in an older ΛCDM checkpoint.

Grammar 1791576 and 1791577 compiled revision cbbf3cd0 with 19 and
18 fields. Their fixed-epoch force tests covered the runs with the
Fourier preconditioner enabled and disabled. The birth tests in 1791576
also exercised recovery of L12 from five shifted paths starting at L8.
An eightfold mass error, a saved maximum of L11 and a gap in the list
each caused rejection. These are tests of the level reconstruction.
An end-to-end restart of a cosmological ΛCDM zoom with this revision
remains to be tested. Existing jobs use their original binaries.

The two numbered artifact manifests identify files in their respective
build directories on Grammar. Verify the local excerpts with
`sha256sum --strict -c artifacts.sha256`.
