# Local curl of the L14 QUMOND acceleration at step eight

Use the [control definitions](../peak_zoom_curl_1777486/). All 30,114,000
L14 leaves had tracer fraction above 0.5. The tracer cut alone does
not exclude any part of this refinement boundary.

| Distance to missing neighbour in cell steps | Cells | RMS curl / RMS Jacobian |
|---|---:|---:|
| 1 | 519,192 | undefined |
| 2 | 391,201 | 0.056451 |
| 3–5 | 1,133,279 | 0 |
| ≥6 | 28,070,328 | 0 |

The nonzero value is confined to stencils that use at least one
acceleration reconstructed directly at the level transition. The zero
in the interior is consistent with commuting centred differences.
The ratio is neither a fractional error in acceleration nor a physical
vorticity. In particular the immediate interface lacks the six same-level
neighbours needed to measure it. For a common interior comparison,
report the intersection of both models' valid cells after the two-cell
exclusion and also report the sample lost at the interface.
