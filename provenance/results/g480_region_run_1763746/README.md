# Group 480 marked gas after halving the expansion interval

Grammar 1763746 at 65b7d5a6 completed eight coarse steps in 24 min 1 s. The effective file /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763746/zoom/effective.nml matched preflight 1763740. The [analysis](../../tools/g480_region.py) checks synchronized energy and mass, requires the same printed energy history and leaf counts as [the earlier half-step run](../g480_half_1763541/README.md) and rejects nonpositive internal energy after cooling. No snapshots or backups were written.

The [thermal moments](zoom/region.csv) at every second step are paired with the [reference](../g480_region_run_1763743/zoom/region.csv). Each value is in K of T/μ and uses gas mass as its weight. The standard deviation measures the spread across cells selected by the advected tracer.

| Epoch | Reference mean | Half mean | Reference standard deviation | Half standard deviation |
|---|---:|---:|---:|---:|
| 1 | 115.414 | 113.929 | 7.933 | 4.499 |
| 2 | 99.724 | 97.305 | 15.420 | 8.409 |
| 3 | 85.930 | 82.882 | 22.627 | 12.285 |
| 4 | 74.434 | 70.551 | 29.365 | 16.437 |

At epoch four the mean changes by about −5.2 percent and the dispersion by about −44 percent. The continuous tracer mean changes from 74.438 to 70.555 K. The marked mass fraction changes from 0.001382314 to 0.001382400. Similar mass fractions do not imply identical cell membership. The whole-box mean changes from 96.476 to 83.292 K and its dispersion from 76.897 to 48.389 K. The smaller mean shift in the marked region alone cannot establish convergence of its thermal distribution. The next [two integrations](../g480_region_run_1763846/README.md) check the sign and magnitude of successive changes.

Verify retained files with `sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256`.
