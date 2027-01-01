# Group 434 HJM and wave continuation at redshift 85.87

Grammar 1768464 passed the restart check in 2 min 25 s. Job 1768465
completed the HJM continuation in 49 min 34 s. Both exited with code
zero. The all-wave reference is job 1767746. The two histories use
the same periodic 512³ mesh and reach the same scale factor after
50 matched gas and dark-matter intervals.

| Comparison | RMS force difference divided by the wave total force RMS |
| --- | ---: |
| HJM and wave on the native 512³ mesh | 2.96198% |
| Both native outputs projected onto a 256³ mesh | 2.96212% |
| Earlier 256³ HJM history and 512³ wave history, projected onto 256³ | 2.96206% |

The HJM density-contrast difference on the native mesh is 4.59871% of
the wave density-contrast RMS. The gas and dark contributions to the
force difference are 0.001977% and 2.96000% of the wave total force RMS,
respectively. On the native HJM mesh the largest dimensionless curvature
diagnostic is 0.007661. These statistics measure a difference between two
numerical representations at a pre-collapse epoch. Both calculations
can contribute to the difference.

The [original checksums](artifacts.sha256) for [the comparison](comparison.json)
and [the restart diagnostic](restart.json) were verified before and after
copying. The HJM raw dump is recorded in the [cleanup ledger](../rar_benchmark_raw_cleanup_20270101/README.md).
