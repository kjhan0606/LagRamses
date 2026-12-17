# Zoom input storage: geometric minimum

Grammar job `1768703` completed with exit code 0 at revision `cd100f3423febb9000355591fc255595ee3f5abe`. It used existing group 434 and NGC 7793-scale parent traces and created no IC fields or snapshots. Its checksummed output is `/gpfs/kjhan/RAR_QUMOND/analysis/zoom_bounding_budget_1768703`.

For each 3-R200c trace, we found the minimum periodic axis-aligned box containing the entire parent cells and expressed its extent on the level-12 mesh. The minimum listed storage assumes 12 rectangular float32 fields, as in the archived group 434 GRAFIC level-12 output.

| Group | Level-12 box dimensions | Lower bound for 12 fields |
|---|---:|---:|
| 434 | 304 × 448 × 272 | 1.66 GiB |
| 487 | 848 × 1552 × 352 | 20.71 GiB |
| 498 | 784 × 928 × 480 | 15.61 GiB |
| 503 | 1168 × 1520 × 672 | 53.33 GiB |

These are **not** actual generated sizes or safe resource requests. They exclude ellipsoid expansion, padding, lower levels, FFT working arrays, noise caches, metadata and RAMSES snapshots. They assume full parent-cell coverage; a mask that covers only cell centers has a different requirement. The original group 434 generation used 26,501,272,945 bytes for IC and working files, illustrating why a lower bound cannot be treated as a total estimate. The point lists cross or approach periodic faces and require an explicit geometry/coverage check. In particular, blindly adopting the previous 96 GiB IC-and-work budget or 128 GiB memory request for group 503 is not justified. Calculate generator dimensions and FFT workspace before submitting a new IC run. Candidate selection remains a scientific decision, not a storage-only ranking.
