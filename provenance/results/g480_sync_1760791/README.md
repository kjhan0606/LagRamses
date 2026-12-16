# Group 480 synchronized L12 velocity updates

Grammar 1760791 at d94dc04a, build 1760778, completed in 2 h 51 min 37 s. This early DMO run used 110,480,476 particles including 90,665,496 at L12, with no snapshot or backup. The effective namelist was /gpfs/kjhan/RAR_QUMOND/runs/g480_sync_1760791/effective.nml. The [checks](../../tools/g480_sync.py) reproduced the [baseline](../g480_series_1759575/README.md) ten-channel samples and checked the sum of individual velocity kicks over each of 187,520 blocks with 64 particles per block. All 13 [epochs](sync.csv) passed. The maximum scaled additive discrepancy was below 1.45 × 10⁻¹⁵. This checks accounting, not absolute force accuracy.

The [two-resolution comparison](../g480_motion_1760797/README.md) verified both complete series on Grammar. Large binaries and logs stay in the run directory. Check retained files with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256 velocity.sha256`.
