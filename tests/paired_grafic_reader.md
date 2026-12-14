# Paired LCDM particle reader

On Grammar, after the restricted IC job has passed its artifact checks,
build the existing test_grafic_zoom_reader target with the matched CPU
configuration in an isolated checkout. Within the allocated job run

    python -B tests/check_grafic_zoom_particles.py bin/test_grafic_zoom_reader --paired-lcdm "$ic/paired/lcdm"

Use a single process. This invokes the existing sample cases as well as
the full paired particle case. No RAMSES time loop or dump is requested.
The test constructs the prescribed hierarchy in memory. The independent
reader checks the two masks on disk and verifies every reported leaf,
including its ID, particle type, mass, displaced position and velocity.

A 16³ base with 4³ refined cells has 4032 coarse and 512 fine particles.
Their integrated mass in box units must equal 1 minus the baryon fraction
from the extended header. The paired case requires explicit displacement
files on both levels. It excludes external IDs and velocity-derived shifts.
It exercises init_part on a prescribed tree. A full run still has to
verify that AMR constructs this tree from the mask, deposits the correct
density and advances the coupled system.

The Python test_paired_grafic_reader suite supplies synthetic stdout to
test the verifier. Only the compiled reader invocation checks init_part.
