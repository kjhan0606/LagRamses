# Uniform external-flux subtraction across occupied AMR boundaries

Grammar job 1765853 compared the original build 1764118 and the isolated
arithmetic experiment in build 1765834. Both use a 32³ periodic base grid
and a fixed partial refinement patch with 4,096 occupied level-6 octs.
The initial matched AMR leaf tables contain 61,440 leaves. All seven
runs completed. No simulation snapshots or backups were written.

|Comparison|Largest regional relative force RMS change|
|---|---:|
|Original and revised, strong oblique wave|1.42e-14|
|Original and revised, weak oblique wave|1.44e-13|
|Revised weak oblique wave, two and four MPI ranks|1.25e-14|
|Original and revised, zero external field|0|

The weak case on the AMR patch completed with both binaries. The
initial phantom imbalance fell from 2.67e-14 to 1.93e-16 at the same
two-rank decomposition. In the fine interface region, the weak-field
force changes by 1.31e-13 in relative RMS. Changing the revised run
to four ranks changes the same regional force by 7.03e-15. The
zero-field force arrays agree exactly on the common native leaves.

The experiment removes a constant flux with zero divergence before
accumulating the perturbation. The
[preceding uniform-grid run](../qumond_external_recenter_1765834_1765837_1765838/)
recovered the 64³ weak oblique wave previously rejected by the
conservation check. Together the tests isolate the arithmetic change
for initial forces on uniform and occupied AMR meshes. The current
source also includes FFT preconditioner caching and profiling absent
from the experiment. Build 1765857 applies the arithmetic patch to
the current solver source. Grammar 1765858 and 1765859 repeat the
occupied AMR and small-amplitude uniform controls on that build.
The in-flight Group 434 runs retain the original executable.
