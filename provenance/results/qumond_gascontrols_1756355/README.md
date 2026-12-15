# Time step and reconstruction sensitivity of L8 gas positivity

Grammar 1756355 used fe935d2 to reconstruct the incoming phase-zero
energy over the full mesh. The three initial leaf tables are identical.
The 43 target cells are fixed by the [original failure](../qumond_kickenergy_1756188/README.md).
The analysis compares the last hydro update at elapsed code time 0.4.
The table marks the status of each simulation separately from completion
of the diagnostic. The original calculation failed before finishing its
eighth step. The half-step trial completed the 16th gas update but ran
out of particle slots during subsequent stellar processing. The
[zero-slope control](../qumond_eightflat_1756212/README.md) completed
all eight steps.

The first analysis 1756240 exceeded 2 GiB while parsing logs.
1756327 streamed the relevant lines but counted the header-only file
opened after the last update. The final reader verifies its index
and byte-for-byte header before excluding it. Each update must still
include every leaf exactly once at the recorded level.

| Run | Minimum in original 43 | Minimum over all leaves | Nonpositive |
|---|---:|---:|---:|
| Original dt 0.05 | -1.50553e-6 | -1.50553e-6 | 43 |
| dt 0.025 | 2.97451e-6 | 1.49196e-8 | 0 |
| Zero slopes at dt 0.05 | 4.05131e-6 | 1.62332e-8 | 0 |

The [two-axis mask change](../qumond_widecheck_1756273/README.md)
preserved the exact set of 43 affected positions. Either reducing
the step or eliminating reconstructed spatial slopes removed the
negative states at the measured endpoint. The shorter step retains
the original spatial scheme and is the preferred candidate for the
[capacity replay](../qumond_eightroom_1756322/launch.md). These
whole-run changes can alter star formation, gas and feedback history.
They cannot identify a unique local cause or establish convergence.
The completed column counts gas end markers only.

[Per-step energy checks](controls.csv)
