# Matched G451 analysis at level 13

After both native L13 snapshots reach the common scale factor
0.020007157295233967, the analysis measures gas in the same
registered parent cells and selects a stellar association
independently in each model using the G451 tracer. It samples
the existing stellar-frame RAR diagnostic only where an
association provides a usable rotation frame. It also
measures gas and stellar masses and brackets the enclosed
CDM count at the selected stellar centre.

The original L13 checkpoint fixes the map from CDM particle
IDs to masses. The analysis checks each mass class against the
[verified initial hierarchy](../g451_l13_prepare_1914078/capacity.json).
The highest initial refinement level is 13. Its smallest CDM
particle mass is about 3,111 solar masses. The million-particle
criterion applies within the measured stellar association's
R200c, using the finest mass class. The analysis validates the
CDM identities a second time in the later snapshot.

The [sixteen software tests](tests.txt) use small fixtures.
The Slurm analysis reads the verified pair and writes compact
measurement tables. It requests two CPUs and 16 GiB for
up to 90 minutes. The two integrations schedule their own
outputs and the analysis writes no simulation snapshots.
