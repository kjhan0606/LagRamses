# Snapshot mode selection regression

The analysis driver at db92ac63 dispatched only the ΛCDM comparison.
A Newtonian request would have returned the synthetic test summary.
We found this before the old analysis started. We replaced pending
analysis 1777589 with 1777754 on the same simulation dependency 1777551.

Grammar 1777752 checked both branch selections with an injected function
and repeated the shifted lattice and missing-cell tests. Revision
27f0d06e also checks the science output after the program returns.
It requires the requested model, epoch and nine nonempty path samples.
Only the later snapshot jobs can supply physical results. The ΛCDM
analysis 1777577 was submitted before the Newtonian mode existed and
uses the earlier key lcdm_rms for the reference RMS.
