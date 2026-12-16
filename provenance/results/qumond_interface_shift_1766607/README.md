# Sensitivity of the early QUMOND interface residual to patch position

Grammar job 1766607 compares the centered quarter-box refinement
region from job 1766578 with the same region shifted by a quarter box
in the x direction. Both use the same 32³/64³ hierarchy, Group 434
executable, low-pass gas density and velocity fields, z = 49 background,
and zero external field. Input density and velocity files are byte
identical. A separate comparison matches all 36,352 native leaf cells
after the exact periodic shift. The initial gas field is not shifted.

For 1536 equal-area fine subfaces, the metric differences the fine
and coarse residual vectors after subtracting the common 256³ sampled
spectral reference. It divides the vector-jump RMS by the reference
force RMS over the paired endpoints of the respective interface.

| Field | Centered patch | Shifted patch |
| --- | ---: | ---: |
| Newtonian | 1.399% | 1.537% |
| QUMOND | 1.476% | 1.683% |
| QUMOND minus Newtonian | 1.479% | 1.688% |

Changing nonlinear spectral sampling from 128³ to 256³ changes the
QUMOND jump by 0.00364% and 0.00482% of the respective reference RMS.
The two normalizations use the forces at different physical interfaces.
The difference reflects sensitivity to the selected patch and local
field, and is not a universal accuracy bound.

Job 1766603 produced the same shifted summary byte for byte. Job
1766607 added the native geometry registration check and passed all
periodic-face regression tests and input, prior and output checksums.
Each job used one Grammar CPU with 16 GiB and a 30-minute limit. No
full simulation snapshots or backups were written. The sampled density
retains modes through seven. Evolving galaxy boundaries and unrepresented
small-scale power remain outside this measurement.
