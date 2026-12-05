# DDO 52 force predictions at three grid resolutions

Grammar job 1630196 completed in 1 min 13 s with exit code 0:0. The job used one CPU and peak RSS was 14,835,640 KiB. The run directory occupied 3,583,488 allocated bytes and contained no snapshots. The completion marker and checksums for all inputs and products passed verification. [Accounting](slurm_accounting.txt) · [Output policy](output_policy.txt) · [Checksums](results.sha256)

The discrete periodic reference used the same two H I maps, stellar map, vertical profiles, and 64 kpc box at all three resolutions. The comparison uses the three-ring curvature at 36″, 72″, and 108″ from [the baseline calculation](../ddo52_reference_baseline_1618446/README.md). All 36 shared-map cases retained lower QUMOND curvature than the halo prediction at every resolution. The 256³ run reproduced the baseline gaps to within 10⁻¹² dex.

| Mesh | Cell width (kpc) | QUMOND minus halo across shared-map cases (dex) | Closest separation with independent maps, NFW (dex) | Closest separation with independent maps, DC14 (dex) |
| --- | ---: | ---: | ---: | ---: |
| 128³ | 0.50 | −0.08248 to −0.03970 | 0.03864 | 0.04040 |
| 256³ | 0.25 | −0.08732 to −0.04315 | 0.04196 | 0.04301 |
| 512³ | 0.125 | −0.09228 to −0.05409 | 0.05409 | 0.05463 |

Across independent choices of map and mesh for the two models, the closest separations are 0.03678 dex for NFW and 0.03731 dex for DC14. The largest change in a matched gap from 256³ to 512³ is 0.01328 dex, for the robust map and an NFW halo. The signs are stable over the tested grids. The largest fine-grid change exceeds the corresponding coarse-grid change, so no asymptotic error bound follows from the three meshes. The comparison holds the periodic volume and prepared source geometry fixed. Validation against the compiled solver and the comparison with observed circular speeds remain separate. [Matched gaps](resolution_gaps.csv) · [Ring forces](resolution_rings.csv) · [Model ranges](resolution_summary.json)
