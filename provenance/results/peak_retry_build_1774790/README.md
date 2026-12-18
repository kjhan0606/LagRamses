# Grammar build 1774790

The isolated build applied provenance/tools/peak_retry.patch from the
commit in revision.txt to the source in donor_source_revision.txt.
It relinked the modified Godunov routine against the FFT build 1764118.
The periodic uniform-grid test permits one synchronized first-order
transport retry if any raw thermal energy density is nonpositive.
The forced exercise also retries a valid step. Neither path is enabled
in the production solver by this diagnostic build.

Run `sha256sum -c compact.sha256` here for the copied build records.
The full manifest artifacts.sha256 applies in
/gpfs/kjhan/RAR_QUMOND/builds/peak_retry_1774790 on Grammar.
Its executable digest identifies the binary used for both preflights
(1774801 and 1774802) and both time-step tests (1774871 and 1774873).
This record establishes build provenance only.
