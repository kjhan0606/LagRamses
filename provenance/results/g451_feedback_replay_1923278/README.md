# G451 QUMOND from redshift 39 to 29

Grammar [job 1923278](submitted.txt) will check the restart from
1910324 once [1913546 succeeds](queue.psv). The latter runs revision
5f77ef659663a9f3c9d84b9ab5c793feb6e9c4a2, which predates the per-star
feedback clock check. The [read-only analysis](../../tools/g451_feedback_replay.py)
uses [this revision](revision.txt). It reads each writer's own output,
compares the parent checksum with the reader's input record and checks
the birth logs from every rank. The [request](preflight.json) uses
two CPUs, 4 GiB and up to 20 minutes. No additional dumps are scheduled.

The analysis compares the elapsed proper time recorded at the two
outputs with the integral of da/(a H) for the matter, curvature and
cosmological constant in the headers. It uses the code time unit
divided by the square of the scale factor to convert to Myr. The
relative difference measures the departure from the continuous
expansion history. It has no imposed acceptance threshold.

If the output contains stars, the code checks their identities, birth
times, processed feedback ages and mass return. These measurements
cover the whole volume. A result of `no_stars` only tests the empty
catalogue and background clocks. The [16 tests](tests.log) use
synthetic particles. The [small box](../g451_feedback_age_1923192/)
provides a separate check with live stars and black holes.
