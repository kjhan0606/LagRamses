# Hydro input preparation for the G451 level-13 pair

The field preparation reads the verified paired GRAFIC products
and links the existing density, velocity, displacement and mask
fields. It writes the primordial hydrogen and helium abundances,
zero metal abundance and the model-specific tracer fields on all
six IC levels. The original view uses levels 8 through 12. The
finer view uses levels 8 through 13 and a finest Lambda CDM
particle mass of approximately $3.11\times10^3\,M_\odot$.

Both reader input decks use the established gas cooling, stellar
and AGN settings and the same physical cell size at stellar birth.
The L13 values set the particle mass cut and refinement thresholds.
The initial mesh and CDM allocation have at least 25 per cent
headroom above the predicted Lambda CDM hierarchy and use the
existing runtime capacity growth. The QUMOND deck uses the same
mesh allowance and the established gas-only particle allocation.
The subsequent reader run measures the realized meshes and
checks the resource estimates.

Grammar 1911444 passed [three regression tests](tests.txt) with
candidate revision 43e069b0d8d0d078d99adf2d95d4de0e04425fdf.
The tests checked byte-for-byte agreement with both established
L12 namelists, the six-level chemistry and tracer view on
synthetic GRAFIC inputs, and the hierarchy accounting at L13.
The published source was compared with the staged test files.
