# How the original redshift 49 fields respond to grid spacing

The archived inputs of the original 16, 32 and 64 cell grids (1758435 and 1758762 for the two larger grids) use the original baryon transfer. The second transfer table is a separate experiment. The scalar comparisons in `analysis/growth.csv` and signed Fourier differences in `analysis/vectors.csv` refer to common scale factors. Each base grid has one additional level over the central quarter of each axis. Only the Newtonian gas control and the QUMOND gas calculation share the same initial baryons and clock. The live dark matter branch uses its own primordial transfers and expansion history. All three runs cover early adiabatic growth in a small box. Galaxy formation, rotation curves and the RAR remain outside the measurement.

## Resolution dependence at redshift 47

For the QUMOND minus Newtonian gas density field, the change relative to the finer result fell from 2.956% to 0.665% over all retained modes when the mesh pairs advanced from 16 versus 32 to 32 versus 64 base cells along each axis. For modes with 5 < |j| <= 7, the change fell from 40.88% to 10.51%. The 64 cubed run gave gas density contrast growth factors of 1.04122 under Newtonian gravity and 1.10134 in QUMOND. The live dark matter branch at the same redshift retained a thermal excess. Internal energy relative to its initial value was 1.637, above the bound of 1.286 from smooth compression. Further tests of the gas treatment are needed to interpret differences between cosmologies.

## Replaying the particle count

The ordinary binary64 cold mass sum differed from the expected mass by about 3.36 parts in a trillion. The original threshold of 2 parts in a trillion was retained for the independent sum. Grammar jobs 1759272 and 1759331 accumulated masses in binary128 and checked each particle against one of two mass classes. At all 121 recorded stages the tallies were 258048 and 32768. The wide sum rounded to 0.843486669279179258. All regenerated gas density and entropy files matched the originals byte for byte.

The first replay measured repeated visits to particle addresses. The second replay located early list termination. The parent traversal accounted for all particles once following the merge. Rebuilding the parent list at the next start can replace links still referenced by the old fine lists. The diagnostic stopped on any missing parent address, invalid nonzero index, invalid fresh list or repeated address within a fresh list. The only early exits observed were zero sentinels in retired fine lists after a parent rebuild. Zero sentinels appeared at 38 starts, at most four per start. The ordinary inventory matched the original at each stage. The test concerns the single-rank, two-level fixture and does not establish general AMR force accuracy.

## Initial gas density

The level 6 Newtonian gas inventory gave 0.999999999999565 for the unit box at the initial time. Job 1759400 used the stored initial leaf densities in the order of the original traversal to replay the binary64 sum, checked the result against the printed mass and used a second sum with Python math.fsum for comparison with the restricted density field. The absolute tolerance remained 2e-13. The compensated and restricted initial gas masses were both 0.9999999999999962 for both gas-only runs. All later steps use the logged sums directly. The four initial mass values for each branch are recorded in `analysis/audit.json`.

## Reproduction

`mass` contains the original precision diagnostic. `replay` contains the added address check. `analysis` records the comparison, source revisions and test suite. The command `sha256sum -c local.sha256` checks the portable files. The original input and raw hash lists also refer to files retained in the Grammar run directories. The archive omits executables and full raw fields.
