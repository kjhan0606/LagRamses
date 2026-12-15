# L8 capacity replay

Grammar 1756322 ran the [16-step repeat](launch.md) with the d8827b5
executable and 130000 particle slots. The 16 gas updates and the last
stellar update completed. The runner checks for nonpositive states,
solver warnings, unintended outputs and missing final field exports.
The stored checksums refer to the GPFS run in output_policy.txt.

At half step 14 the composite leaf state, physical
sink table and following kick table are byte-identical to the
corresponding inputs used for the [frozen-width analysis](../qumond_frozenwidth_1756430/README.md).
The particle tables agree byte for byte after excluding the first
column, which records the memory slot. All identities and physical
quantities agree. The final published source has 123423 stars. The original
broad fixed cloud prescription remains in use. Completion does not
establish spatial convergence of stellar feedback or seed locations.
