# Particle ordering after black hole capture in the G451 test box

The [row comparison](../g451_capture_audit_1924416/) found a change of
particle family and ID in eight rows at the end of the two runs. Both
catalogues contain four stars and a cloud of 2,109 particles around
the remnant. The cloud particles use a common negative ID. Each star
has a unique positive ID.

Grammar [job 1924429](submission.txt) compares the original files
from 1921491. The [reader](../../tools/g451_capture_rows.py) uses the
integer payload seen by the native reader. It orders stars by ID and
requires a unique mutual nearest neighbour for each cloud particle
in the periodic box. The test checks the cloud mass against the sink
mass in each file. A scaled difference divides the maximum absolute
difference by the largest magnitude in either catalogue for the same
field and family. Position differences use the minimum image. The
[synthetic cases](../../tools/test_g451_capture_rows.py) cover storage
permutations, periodicity, ambiguous neighbours, a mass change and a
change in the high word of a signed ID.

The [submission](preflight.json) requested one CPU, 2 GiB and five
minutes. The spooled script matched the source. The analysis writes
only small tables and logs. It leaves the original strict failure in
place and does not change the executable for any zoom.

## Measured differences at step 4

The [job](scheduler.json) completed. The [matched rows](rows.json)
show a change in storage order for all four stars and 733 of 2,109
cloud particles. All IDs, types and AMR levels agree after alignment.
The stars and cloud members have identical positions. The maximum
distance between matched cloud particles is zero. The smallest distance
to a second candidate is 0.03905 in units of the box length.

| Quantity | Maximum scaled difference |
| --- | ---: |
| Stellar mass and formation epoch | 0 |
| Stellar metallicity | 2.22 × 10⁻¹⁶ |
| Stellar velocity components | 3.35 × 10⁻¹⁰ |
| Cloud mass per particle | 7.78 × 10⁻¹² |
| Cloud velocity components | 5.53 × 10⁻¹⁰ |

The largest scaled difference after ordering is below the original
floating-point tolerance of 10⁻⁶. The eight mismatches in particle
type and ID came from the permutation. The header discrepancy remains
a separate issue. The [original checker](../../tools/g451_q_capture_check.py)
requires matching metadata and row order. Job 1921491 still fails
both requirements. The production QUMOND solver still stops before
a capture. The small-box evidence alone cannot justify enabling
capture for a cosmological restart.

Run the following commands from the archive on Grammar. The last
command checks the submitted files and the original analysis inputs
in the working directory.

```sh
sha256sum --strict -c bundle.sha256
sha256sum --strict -c artifacts.sha256
(cd /gpfs/kjhan/RAR_QUMOND/analysis/g451_capture_rows_1924429 && sha256sum --strict -c inputs.sha256 parents.sha256)
```
