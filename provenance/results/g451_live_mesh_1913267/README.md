# Mesh refinement and stellar counts in G451

At 02:55:51 KST on 2 January 2027, the [running ΛCDM calculation](status_live.json)
had completed 37 updates since the restart. Its mesh at step 809
(redshift 47.345) contained 52,598,505 leaves. The finest occupied
level was 12. The merged particle list contained 51,043,042 dark matter
particles and no stars or sinks. At the separate redshift 39 endpoint,
QUMOND had 48,640,530 leaves, a maximum level of 12, and no stars or
sinks. The two states have different expansion factors. They cannot
measure a difference in star formation between models.

The [live census](../../tools/g451_live_mesh.py) checks each printed
mesh against a global inventory. Each oct contributes eight cells.
Each oct on the next level removes one of these cells from the leaf
count. For ΛCDM the independent particle count comes from the merged
list before AGN feedback. At the same expansion factor QUMOND reports
the inventory after the previous birth call. We require the step labels,
scale factors and total leaf counts to agree. A completed update can
precede its mesh print, so the census can lag the timing estimate.
The scan reads at most the last 16 MiB. The first detection in a
truncated log cannot date the first star in the simulation.

The [replay](mesh_replay.json) checked all 158 QUMOND updates and the
two steps of the redshift 29 restart test. It also recovered level 13
at step 839 of the rejected HLLC run. That run tests the log format
across a refinement change only. The [tests](tests.txt) exercise the
level 20 transition and reject inconsistent populations or missing
levels. The configured stellar birth level is 20. Reaching that level
alone does not establish that a leaf satisfies the local gas criteria.

On Grammar, run this check from the directory containing this record.

```bash
set -eo pipefail
sha256sum -c bundle.sha256
/home/kjhan/miniconda3/bin/python -IsB replay.py | cmp - mesh_replay.json
```
