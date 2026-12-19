# QUMOND native gravity cloud restart identity

Grammar build 1782859 used c457998a, NVAR=19, CHEB8 and the existing
composite birth switches. Test 1782902 used eadd9f8a, four MPI ranks on
grammar040 and one thread per rank. Both completed. The live writer had
run on grammar027. No multi-node communication was exercised.

For synchronized evolving PIC checkpoints the six new header attributes
encode schema 1, kernel 1 (uniform cubic top hat), units 1 (full side
in comoving code length), particle width, sink width and box length.
The inactive sink field is zero. The old source-mode bits are unchanged.
The runtime checks rank agreement and compares exact saved widths before
publishing sources. Default widths remain one levelmin cell.

* Mode 127 restored 33 stars and two sinks at step 4 with particle width
  0.25 and sink width 0.125 in a unit box. The next step matched the
  continuous writer's printed clock and interval. The printed gas mass
  difference was 9.99e-16. This checks one scalar, not fieldwise continuity.
* Changing either width separately or changing only rank 1 failed before
  native model output. Missing metadata without opt-in, a populated
  legacy roster with opt-in, and an empty roster without a receipt all
  returned nonzero with the expected diagnostic.
* The archived 1782656 binary wrote a real mode 63 step 1 checkpoint
  with n_star raised to 1e9 only for the empty fixture and its reader.
  Both particle counts and both sink counts were zero. The new executable
  restored it for one step with the original widths. The launcher rejected
  a wrong manifest digest and a changed particle width.

The trust boundary is the fixed launcher. It captures the parent manifest
digest after the isolated writer exits, checks the HDF5 file, COMPLETE,
inputs, executable and rank logs, compares the logged widths to the
declared settings, issues and checks the receipt before launch, and
rechecks hashes after the test. Fortran checks the receipt fields and SHA
syntax. It cannot authenticate the file by itself. A historical import
requires a trusted manifest and width record. RAR_QUMOND_LEGACY_EMPTY_CLOUD=1
alone does not authorize migration. Living legacy rosters remain blocked.

## Preserved attempts and storage

1782874 stopped on the output-count assertion. The old foutput=1 writer
saved steps 1 and 2 with nstepmax=2. Its live mode 127 writer saved only
step 4 and supplied the unchanged modern checkpoint to 1782902. The
zero-dump 1782883 stopped because the presumed empty legacy step 1
already had eight stars, zero sinks. The guard correctly reported a
nonempty roster before the expected missing receipt. Both jobs failed
their fixture assertions. The final empty writer used nstepmax=1 and
checked the four counts before restart.

Four test HDF5 data files totaled 176437824 bytes, including the three
from 1782874. No science outputs, backups, or resume snapshots were made.
Manifests refer to /gpfs/kjhan/RAR_QUMOND/runs/astra_cloud_identity_1782902
and its links. This test does not validate a mode change, malformed
attribute recovery, threaded execution, or narrow high-resolution cloud
support near coarse leaves. The L14 to L21/L22 refinement and force
resolution question remains open.
