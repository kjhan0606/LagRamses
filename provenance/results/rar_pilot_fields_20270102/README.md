# Duplicate initial fields in nine completed zoom tests

On 2 January 2027 at 03:12 KST we freed 2,501,604,352 allocated bytes
(2.33 GiB) on Grammar. The [ledger](replaced.tsv) deducts the space
used by the new links and excludes [earlier work](../rar_test_copies_20270102/).

In each of the [six pilot regions](../peak_pilot_summary_1775426/),
the QUMOND and ΛCDM runs used the same white noise at each of three
levels. The 18 duplicate files in the QUMOND directories now point
to the corresponding ΛCDM files in the same region. The regions
remain separate. We also replaced 49 copies of refinement masks with
relative links. These include 36 tracer files from the pilots, five
from [G973](../g973_tf9_1794390/) and eight from the two
[G205 tests](../lcdm_g205_z99_windowed_spectra_1578622/).
We preserved every snapshot and all density and velocity fields.

We checked [all 134 SHA-256 digests](hashes.json) against the recorded
values and verified each link. Keep the [read-only originals](protected.json)
with their dependent files. Use independent copies for future edits.

All [nine jobs](accounting.psv) had finished successfully. We checked
[both queues and 88 RAR scripts](queues.json) before replacing the copies.
We changed no jobs. The [checks](verified.json) covered the same 832
protected G451 paths before and after the changes. Five checkpoints
and 209 initial condition files passed metadata checks. Of the 482
files listed in the manifests, 324 passed digest checks and 158 passed
metadata checks. The scripts and file identities are available on
Grammar in `/gpfs/kjhan/RAR_QUMOND/audits/rar_pilot_fields_k6FTatKW`.
