# DDO 52 | Does a larger refined volume improve the predicted contrast?

Grammar 1775651 compares [four enclosing blocks](../ddo52_native_gap_1775329/)
and [four displaced boundaries](../ddo52_edge_1775604/) with the same
full-density periodic FFT prediction at each spacing. Each halo family
has 18 cases (two H I maps and nine halo prescriptions). The statistic
is the QUMOND contrast minus the halo contrast at 36, 72 and 108 arcsec.
The table reports the largest absolute difference from the FFT value
in dex. R and Z denote half-widths in the plane and vertically, in kpc.
All displaced geometries start with R6Z1 and limit the final refinement
along one axis. We interpolate at actual leaf centres in these tests.

| Geometry | NFW 250 pc | NFW 125 pc | DC14 250 pc | DC14 125 pc |
|---|---:|---:|---:|---:|
| R6Z1 | 0.000611 | 0.001005 | 0.000637 | 0.001015 |
| R8Z1 | 0.000762 | 0.001044 | 0.000796 | 0.001059 |
| R6Z2 | 0.000852 | 0.000924 | 0.000850 | 0.000915 |
| R8Z2 | 0.000959 | 0.000955 | 0.000959 | 0.000948 |
| x at 3.5 | 0.007219 | 0.004119 | 0.006995 | 0.003947 |
| y at 3.5 | 0.013284 | 0.005469 | 0.012897 | 0.005270 |

At fixed R6 the taller block improves all 36 cases at 125 pc but none
at 250 pc. Enlarging the volume does not yield monotonic improvement.
The four enclosing blocks all agree with the corresponding uniform
grid to within 0.00106 dex. The uniform calculation has its own spatial
discretization error. This is a comparison of numerical methods at
matched resolution, not a continuum accuracy estimate. In particular
the favorable 250 pc x5 result does not persist at 125 pc. Keep the
three rings inside the finest block and test multiple spacings.
