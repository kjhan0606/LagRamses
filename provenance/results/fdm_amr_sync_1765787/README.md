# Verified synchronous gas and FDM clock on a partial two-level hierarchy

Grammar build 1765785 compiled revision `d74b66f4`. Validation 1765787
advanced the same fixed L6–L7 hierarchy with 4096 L7 octs using all-wave
and HJM-parent/CN-wave-child representations. The runs had no particles,
no AMR subcycling, and no snapshots or backups. The simulation and
verification checked the runtime logs and input checksums.

[The clock result](clock.json) records four completed coarse steps in
each model. Every level advanced FDM and gas by the same accepted
interval, with zero mismatches and no zero-duration FDM call. The
total interval is 0.22172869671305034 in code time. The first interval
is 0.055562297367072494 and the last is 0.055302254320734927. The
[dispatch records](dispatched_intervals.txt) confirm one parent-first
FDM advance per level and show no dispatch after the fourth step.
The earlier [initialization-only comparison](../fdm_amr_init_1765770/)
recorded eight mismatches in each representation on the same patch.

The parent and child selected identical intervals in this run, so the
test does not exercise a stricter fine-level bound after the parent
selection. The test establishes the synchronous ordering and variable
step accounting. It does not establish conservative transport or force
convergence at the interface, and does not test subcycling. Grammar
1765791 follows with a matched-epoch density and force comparison.
