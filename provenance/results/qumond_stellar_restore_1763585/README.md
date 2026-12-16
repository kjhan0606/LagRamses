# QUMOND restart with active stellar and black hole sources

Grammar job 1763585 splits the cosmological QUMOND box at coarse step 4. The checkpoint contains 320 stars and one active black hole. The comparison at step 8 contains 644 stars in both arms. The reader restores the domain ownership, proper time, source generation, stellar identity and age arrays, and AGN reservoir. Both gravity fields are reconstructed from the restored gas and bodies.

The maximum relative differences, scaled by each field's peak absolute value, are \(5.02\times10^{-11}\) for the gas variables and \(1.39\times10^{-11}\) for the stellar variables. The stellar birth and committed-age arrays agree exactly. The black hole gains \(9.44741\times10^{-11}\) in code mass units across the comparison interval. The sum of committed AGN heat is \(4.48302\times10^{-11}\) in code energy units. The continuous and restored arms agree to the reported precision in both transfer totals.

The run uses four ranks on a fixed refinement hierarchy in a periodic box. The three HDF5 files, simulation logs, and executable are under /gpfs/kjhan/RAR_QUMOND/runs/rar_hilbert_restore_1763585. A restart across changes of refinement and the full Group 434 zoom remains to be measured.
