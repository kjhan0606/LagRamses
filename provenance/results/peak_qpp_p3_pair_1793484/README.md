# Regression before comparing q_PP at two epochs

Grammar 1793484 tested revision 1a09c677 with one CPU and 8 GiB.
The updated readers reproduced the QUMOND report from 1782466 and
both ΛCDM reports from 1791636 byte for byte. These runs use the
earlier stellar configurations.

The four analytic vector fields have shifted origins, independent
masked cells and different uniform translations. At separations of
1, 4 and 16 cells, all three depth cuts recovered the expected
projections of +1.5 and −0.5. The change in QUMOND relative to the
change in ΛCDM had an rms ratio of 0.75 in this synthetic test.
These numbers test the estimator. The new L22 runs must still pass
their own restart, cooling, field and source checks.
