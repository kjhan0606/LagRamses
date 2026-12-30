# Checking the G451 ΛCDM particle count on the full zoom mesh

Grammar job 1897531 restarted [the original eight-rank checkpoint](policy.txt) with [the corrected reader](../g451_live_build_l_1897471/) and the original Hilbert partition. The previous HDF5 restart had [reported all dark matter as cloud particles](../g451_live_audit_1897478/results.json) in the text header. On step 576, the [header and the HDF5 tags](header.json) now give the same counts. All 51,043,042 particles were dark matter. The code found no stars or black holes.

The [four updates](restore.txt) took 213.34, 206.78, 206.84 and 206.62 seconds. The [Slurm elapsed time](slurm.psv) of 1,070 seconds includes startup, the temporary output, the final gravity calculation and verification. The [output](summary.json) at redshift 58.617 contained 52,667,847 leaf cells. The maximum hydrogen number density where the tracer fraction exceeded one half was 0.07867 cm⁻³. This diagnostic replay does not change the time reached by production job 1804836.

Job 1897595 needs this snapshot and the corresponding 32-rank snapshot for the [spatial comparison](../g451_l4_check_1897587/). The temporary file is distinct from the production restart at redshift 48.982. The parent file was 17,016,522,480 bytes. The 17,016,534,480 bytes in the original storage estimate differ by 12,000 bytes. The new HDF5 file used 17,016,541,928 bytes, within the 20 GiB allowance.

Verify the archived files with `sha256sum --strict -c grammar.sha256 evidence.sha256`. The raw output and complete MPI log digests refer to the separate run directory on Grammar.
