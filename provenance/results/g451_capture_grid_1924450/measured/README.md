# G451 capture restart after the HDF5 writer correction

[Grammar job 1924450](accounting.psv) completed in 63 seconds. The
[isolated build](build.txt) used the [revised writer](../../../../patch/lagRamses/backup_hdf5.f90).
Only the writer changed among the rebuilt Fortran sources. All
[ten tests](validation.txt) passed before the five small runs.

At step 2 the new header recorded 28 owned octs on MPI rank zero.
At step 4 both the continuous and restarted calculations recorded 29.
The [per-level counts](result.json) give the same number in each case.
At step 4 the four ranks owned 29, 34, 37 and 34 octs. The original
[discrepancy](../../g451_capture_audit_1924416/) of zero versus 101
did not recur.

The comparison covered 81 attributes and 215 datasets. Every attribute
agreed. Four stars and 733 cloud particles changed row. After matching
by identity and position the largest scaled difference was 5.53 × 10⁻¹⁰.
The serial and four-rank close pairs left sink 2 at step 0. Both
branches of the four-rank restart reached step 4 with one sink. The
separate promotion from step 4 to step 5 preserved all 33 original
stars and ended with 41 stars and one black hole. Sink 1 survived
and rank zero owned 44 octs. The promotion uses the enlarged spatial
capture radius of the test.

The test verifies an opt-in path in a small periodic volume. The
current production zooms still use the earlier guarded executables.
A production transition requires a verified change of executable,
source policy and restart metadata. The test provides no evidence
for star formation in the G451 zoom.

After verifying the [original checksums](artifacts.sha256), the
four [test outputs](removed.tsv) were removed. They occupied
189,267,968 allocated bytes. The original checkpoint input and logs
remain on Grammar. Additional measurements outside the archived
results require another run. Verify the compact archive here with
`sha256sum --strict -c bundle.sha256` and `python3 -IsB verify.py`.
