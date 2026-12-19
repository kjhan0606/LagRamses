# Reject incompatible stellar identities in both directions

Grammar 1791742 ran two four-rank HDF5 reader tests. The ordinary
19-field build 1791685 attempted to read the step 192 checkpoint
from [1791735](../peak_qmpi_1791735/). The experimental build 1791726
attempted to read the ordinary step 80 file from
[1791699](../peak_pop_restart_1791699/). Each ran with the source
checkpoint's physics settings and cloud widths. Both returned a
nonzero status at the stellar identity check before integration.
Neither reader created new outputs or backups. Checksums of the
input copies remained unchanged. This test exercises different
identity lengths. It cannot establish rejection of every possible
malformed or incomplete checkpoint.
