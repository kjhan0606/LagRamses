# J130235-113803 spectral classification under model mismatch

Grammar 1773419 at 54255f5c reproduced the nominal scores from 1773413.
Input and output checksums passed on Grammar. Run sha256sum -c artifacts.sha256
here to verify the archived outputs. No resolved observed velocities were used.

The classifier uses the nominal r-band geometry and isolated fields. We
changed only the synthetic evaluation data, reusing noise draws and the
same thresholds. Each row below uses all six rings, correlated noise and
1024 trials per generating model with equal weights for the two stellar
priors. Rates are percentages of all trials. The balance is inconclusive.

| Evaluation case | Q correct | Q called NFW | NFW correct | NFW called Q |
|---|---:|---:|---:|---:|
| Nominal | 61.52 | 7.13 | 65.04 | 5.27 |
| g geometry and gas profile | 65.23 | 5.86 | 62.01 | 6.93 |
| z geometry and gas profile | 60.25 | 8.30 | 65.04 | 5.47 |
| Normal Newtonian field 0.03 a0 | 45.80 | 14.94 | 65.04 | 5.27 |
| Normal Newtonian field 0.10 a0 | 2.73 | 74.61 | 65.04 | 5.27 |

The optical alternatives change projection, gas brightness and pressure
support at fixed gravity. The external-field cases rescale QUMOND speeds
using the radial force response on a coarser mesh. The NFW trials are
unchanged by construction. Omitting the central ring still gives 73.24%
false NFW decisions at 0.10 a0. These fields are hypothetical. The test
does not measure the host field or establish a preference for either
gravity model. Constrain the environment independently and recalibrate
with the external field included before using this statistic on real data.
