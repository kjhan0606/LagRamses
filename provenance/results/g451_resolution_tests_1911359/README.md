# G451 aperture counts and halo resolution

The RAR tables list the stellar and CDM particle counts by species
within the largest sampled radius. The million-particle CDM target
uses the separate spherical overdensity analysis at the selected
stellar centre in Lambda CDM. The report brackets the finest CDM
count and records coarse CDM contamination. In QUMOND the resolution
analysis measures the stellar particles and gas cells within
proper apertures.

The resolution reader now checks the numerical redshift declared
by the paired output. The redshift-14 regression exercises the
analysis entry point and checks rejection of a redshift-19 snapshot
under the redshift-14 label.

Grammar job 1911359 passed all 20 tests on the source candidate
6033ef4efdd24e395544c57798f248738339098a. The tests checked
the particle census and stellar selection on small fixtures,
the ring forces, the gas and CDM bounds, and the redshift-14
reader path. The published code and the tested Python files were
checked byte for byte. The [test log](tests.txt) and
[input digests](test-inputs.sha256) record the run.
