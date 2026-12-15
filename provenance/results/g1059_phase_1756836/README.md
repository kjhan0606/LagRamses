# Group 1059 shared phases and zoom cost

Grammar 1756836 at 1d9229b3 used the completed L8 and L9 noise files of two runs. The checksums before and after analysis agree. The L12 attempt 1756774 was cancelled deliberately after the L10 noise write to prevent an overrun. Its partial files remain on GPFS. Job 1756821 uses L11 and the [same 810 parent cells](../ddo47_buffer_1756732/README.md) with four L11 layers of padding.

The longest axis controls the cubic density convolution in this MUSIC build. The [logged L12 grid](products/lcdm_g1059_ic_1756774.txt) has 1596 cells per dimension before doubling. A single 3192³ binary64 field requires 242.31 GiB, exceeding the 128 GiB allocation and 96 GiB work estimate. The [L11 geometry](products/lcdm_g1059_l11_1756821.txt) needs 33.84 GiB for one 1656³ field. These are single-array estimates. L11 provides a technical check only. It cannot deliver one million particles within this target.

The parent reference is the original periodic 256³ GR seed at L8 and the [512³ one-fluid parent](../dwarf_parent_ic_1754998/README.md) at L9. Coordinates are in xyz cache order. For the first refinement, the cache begins at twice the parent-cell offset minus twice the base shift minus one quarter of the cache side. We test all eight children of each traced cell. The two zoom domains differ in convolution extent and share the same base shift.

| Comparison | Samples | Relative RMS difference | Correlation |
| --- | ---: | ---: | ---: |
| Both L8 cases vs original | 16777216 each | 1.03e-17 | 1.000000 |
| L9 from L12 attempt vs periodic L9 | 6480 | 0.011797 | 0.999930 |
| L9 from L11 attempt vs periodic L9 | 6480 | 0.010232 | 0.999948 |
| L9 from L11 vs L9 from L12 attempt | 6480 | 0.005319 | 0.999986 |

A one-cell x displacement of the periodic L9 reference drops both correlations below 0.012. [Results](products/summary.csv) show close registration with finite differences under a change of domain. They do not validate the transferred baryon fields, later halo membership or any evolved force. An exact matched-gravity test should reuse a single realized gas field.
