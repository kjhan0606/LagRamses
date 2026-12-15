# Initial conditions with no black hole in the composite solver

Revision d8827b5 introduces RAR_QUMOND_FRESH_SINK=1 for the existing
serial cosmological stellar PIC path. The previous preloaded case still
requires exactly one black hole. Fresh mode requires create_sinks,
no initial stars, sinks or CDM, a positive Mseed, the 18-field chemical
layout, the existing Bondi settings and a cloud smaller than half the box.
For level cap L the start must satisfy a > 8 / 2^L. At L5 this requires
a > 0.25. A z = 49 test with that cap would have an oversized cloud.

The first eligible synchronized stellar endpoint opens the creation
window if the physical roster is empty. The site search starts on the
finest level and stops after a birth. More than one surviving candidate
on a level stops the run. The existing gas debit now also rescales the
conserved element densities in fresh mode. The total metal fraction is
already primitive. The completed interval cannot supply accretion or
AGN heating to its newborn. The next source publication includes the
physical black hole once. Its sampling particles must remain excluded
from the ordinary stellar gravity map.

The review identified the empty initial roster, first-step timing,
scalar debit, absence of retroactive heat and the zero-body remap as
the main risks. Before using this mode for science check the material,
momentum, internal energy and element changes across creation, the new
source integral, kick history, and the next interval's accretion and
heating. Verify both the no-birth and preloaded controls separately.
Existing AMR force sensitivity still applies. This mode cannot model
multiple black holes or their merger history.

Grammar 1755162 passed four compiled guard tests, the earlier orientation
and single-star controls, and the gas and element debit fixture with
qh_fresh_sink active and rar_birth_level zero. The latter substitutes
a low stellar density for the disabled tracer rejection in case 5.
These fixtures check the selection, scalar debit and configuration
excerpts. They do not run the full particle tree or the composite
gravity update. Grammar 1755163 was submitted for the isolated CPU build.
The archived products are covered by results.sha256. The input manifest
points to the original job directory.
