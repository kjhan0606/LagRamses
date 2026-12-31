# Native LCDM LLF control check

Grammar job 1910379 read the verified redshift 48.982
Lambda CDM checkpoint with the original executable and eight
MPI ranks. The log confirms local Lax–Friedrichs transport
with the sound-speed bound on velocity slopes. The run
reached step 774 after two updates. The maximum relative
gas mass error was \(3.85\times10^{-14}\). Stars, sinks and
the CDM particle count were unchanged over the two updates.
The job took 10 minutes and 46 seconds, including restart
and verification. No simulation snapshots or backups were
written.

The verification establishes the input and the first two
updates. Job 1910386 waits for the completed original
Lambda CDM calculation and the recovered QUMOND calculation
at redshift 39. Job 1910387 measures the resulting matched
pair and job 1910401 compares the mixed and matched fluxes.
See the [review and comparison design](../g451_parent_field_match_1910367/README.md).
