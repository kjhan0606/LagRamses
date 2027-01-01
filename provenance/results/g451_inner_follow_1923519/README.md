# G451 follow-up at redshift 39

We selected [111 pairs within the G451 region](../g451_inner_growth_1923502/)
by matching the initial gas density separately in ΛCDM and QUMOND.
We fixed the same parent IDs for both zooms before the ΛCDM output
at redshift 39. The QUMOND output already exists. The comparison
tests whether the excess gas growth in the inner cells persists
from redshift 48.982 to 39. The earlier excess depends on the
motion of the sampling volume.

For each group we sum gas masses before calculating fractional
changes. The primary measurement follows the centroid of the tagged
gas in each model. The second measurement uses fixed comoving
coordinates. The [analysis](../../tools/g451_inner_follow.py) checks
the earlier growth to within 2 × 10⁻¹¹ percentage points and measures
both the change since redshift 48.982 and the cumulative change since
redshift 99. We keep the 64 inner cells without partners separate.
The two wider density intervals use the original 148 and 161 pairs.
No change in gas mass determines membership at the later epoch.

## Execution

Grammar [job 1923519](accounting.psv) waits for the translated
masses from 1923425 after the paired analysis by 1923299.
The [dependency chain](queue.psv) starts with ΛCDM integration
1913267. The analysis reads small tables on two CPUs and requests
2 GiB for five minutes. The [job](../../tools/g451_inner_follow.sbatch)
writes no snapshots or backups and adds no dependency to either
integration.

At registration the [tests](tests.txt) used synthetic data. Accept
measurements only after the job completes and both the completion
marker and checksums pass in the new analysis directory.

```bash
set -eo pipefail
cd /gpfs/kjhan/RAR_QUMOND/analysis/g451_inner_follow_1923519
test ! -e FAILED
grep -Fxq 'G451_INNER_FOLLOW_VERIFIED z39' COMPLETE
sha256sum --strict -c artifacts.sha256 references.sha256 inputs.sha256
cat follow.json
```
