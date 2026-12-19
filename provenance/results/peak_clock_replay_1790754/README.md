# Zoom and uniform scale factors for a fixed time step

Grammar 1790754 (f4212512) completed in 16 seconds. It reran the
analysis on the existing output of 1777535. The code matches the
version pinned for 1790730. The full step-160 report was byte-identical
to the original. The recorded checkpoint contained 47,607,589 leaf
cells and its HDF5 file occupied 10,653,558,992 bytes.

The 153 scale factors after intervals 8 through 160 agree with run
1781089 at the precision of the printed logs. This includes one
interval beyond the step-160 output. The uniform run completed 621
intervals. The scale factor at interval end i is the value after
i + 1 steps because the log starts at zero.

| Completed steps | Scale factor in the uniform run |
|---:|---:|
| 8 | 0.01007596192292711 |
| 160 | 0.01169987779057891 |
| 320 | 0.01387312356273937 |
| 480 | 0.01671340772891731 |
| 620 | 0.01998046112453512 |
| 621 | 0.02000715729523397 |

The staged ΛCDM file for 1790736 matches the step-320 prediction.
The comparison still requires the measured epoch from 1790730.
A smaller integration step would change this schedule. The replay
tested the old mode-63 data and the shared analysis code. The
mode-127 restart at q_PP must pass its own checks when the new
checkpoint is available. This job produced no simulation outputs.

Run `sha256sum -c artifacts.sha256` to verify the archive. The input
manifest references the original Grammar files.
