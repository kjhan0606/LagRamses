# Independent geometry check at the original drift speed

Grammar 1777181 reconstructed L3 parent counts and total buffered leaf
counts from stellar positions in 1777168. The counts agreed at every
index from 5 to 49 with 30 additions and 27 releases over successive
sets. This checks aggregate counts, not cell-by-cell ownership.

The IC, SSP and modified Fortran file hashes matched the failed 1777153
baseline. Removing the slope_type=9 line gave identical namelists.
The two executable hashes differ. The six lines in sections.txt give
the SHA-256 digests of .text, .rodata and .data in that order, each
with baseline first and 1777168 second. All three pairs match. Other
sections were not checked. The velocity impulse is prescribed in the
test build. Replaying the analysis needs TEST_BOOST=0.4.
