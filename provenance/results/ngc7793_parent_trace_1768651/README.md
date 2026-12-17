# NGC 7793 mass-scale ΛCDM parent tracing: job 1768651

This is a preliminary dark-matter-only parent selection, not a simulation of NGC 7793 and not a population prediction. Grammar job `1768651` completed (exit 0), using source revision `63c8a7ecb5c85846a1da6ff5605d9e858edd7c56`. It read the existing z=0 256³ parent and associated HOP/overdensity and ID-to-initial-cell data. It made no initial-condition fields or RAMSES snapshots. The run directory is `/gpfs/kjhan/RAR_QUMOND/analysis/lcdm_ngc7793_shared_anchor_trace_1768651`; its complete-output checksums pass. The compact tables and provenance are copied here, with the original full-output manifest kept for reference. Point lists and the compressed archive remain in the run directory.

From 830 eligible parent candidates, the analysis traced the 12 closest in log mass to the common photometric mass anchor, not a randomly selected or independent galaxy sample. For each, it traced the union of HOP members and particles within 2 and 3 provisional R200c to their parent IC cells. The provisional M200c is based on approximately 1,100 parent particles, far below the desired resolution in a final galaxy simulation. This trace is a mask-design input, not a contamination test.

| Group | M200c [solar masses] | Max center shift [R200c] | Max mass shift | Nearest catalogued qualifying neighbor [R200c] | 3R200c traced particles | Result |
|---|---:|---:|---:|---:|---:|---|
| 503 | 1.326e11 | 0.075 | 1.31% | 3.89 | 4296 | Screen passed; points exported |
| 487 | 1.324e11 | 0.087 | 1.11% | 3.55 | 2563 | Screen passed; points exported |
| 498 | 1.363e11 | 0.056 | 0.24% | 9.03 | 1961 | Screen passed; no point file exported |

Screening required bracketed overdensity crossings, center shifts at most 0.1 R200c, fractional mass shifts at most 5%, and a qualifying neighbor beyond 3 R200c. Only the first two passing candidates by mass proximity were exported; group 498 was not rejected, but appears later in that ranking. The reported nearest neighbor is the nearest listed HOP center with at least 500 particles and at least half the candidate's HOP mass; it does **not** establish isolation. In particular, group 503's qualifying neighbor has HOP mass about 1.76e12 solar masses, and group 487's about 3.25e11 solar masses. Their environments and the selection's effect on the intended sample must be considered before any target is chosen. Group 498's greater separation under this limited metric is not proof of isolation or a reason by itself to select it.

Next, choose targets under an explicit population and environment selection, validate the zoom mask and low-resolution contamination in evolved simulations, and test force and rotation-curve convergence. Phase matching across gravity theories requires theory-specific transfer functions and cosmological assumptions; these ΛCDM traces alone do not identify a corresponding QUMOND or BIMOND galaxy.
