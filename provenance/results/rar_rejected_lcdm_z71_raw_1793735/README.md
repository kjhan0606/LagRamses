# Removal of the rejected z = 71 ΛCDM snapshot

Grammar job 1793735 produced output 00003 after its gas internal energy
failed the post-synchronization checks. The [thermal audit](../zoom_lcdm_transport_1805142/README.md)
records the failed evolution and identifies output 00002 of job 1793479
as the last verified restart.

On 1 January 2027 we removed the HDF5 payload in output 00003.
The [removal record](removed.tsv) accounts for 16,724,574,208 allocated
bytes (15.58 GiB). The [verification](verified.json) confirms that the
earlier restart, the two verified parent outputs, the checked G451 inputs,
and the diagnostic files matched their recorded filesystem identities
or checksums. The [plan](plan.json) lists these files and records the
Grammar and Syntax checks for active references.
