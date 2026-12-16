# All-wave and synchronous HJM controls for the fixed two-level FDM patch

Grammar job 1766056 ran all-wave synchronous histories at
base 64³ and 128³ and a synchronous HJM–wave history at
base 64³. It reused the subcycled HJM–wave histories at
both resolutions. All five histories used the same physical
patch, signed modes and 13 accepted parent intervals.
They reached scale factor 0.0101 with matched gas and FDM
clocks. The three synchronous histories took 13 wave steps
and the two subcycled histories took 26. The maximum
relative global mass drift was 2.45e-15. Slurm reported
exit 0. The input and artifact checksums passed.

The analysis uses one periodic Poisson reconstruction after
depositing each AMR density field on the same 128³ analysis
mesh. The numbers in the first two columns divide the RMS
difference in force histories by the RMS force change in
the base-128 all-wave run in the same region. The last two
columns divide the RMS difference in the final forces by
that run's final force RMS.

| Comparison | Fine interface, force change | Coarse interface, force change | Fine interface, final force | Coarse interface, final force |
| --- | ---: | ---: | ---: | ---: |
| All-wave base 64³ versus 128³ | 16.59% | 27.48% | 1.873% | 1.099% |
| Subcycled HJM–wave base 64³ versus 128³ | 7.17% | 21.24% | 1.348% | 1.027% |
| Synchronous HJM–wave versus all-wave at base 64³ | 30.35% | 15.82% | 2.573% | 0.322% |
| Subcycled versus synchronous HJM–wave at base 64³ | 0.211% | 1.028% | 0.0179% | 0.0209% |
| Subcycled HJM–wave versus synchronous all-wave at base 128³ | 43.01% | 12.62% | 3.646% | 0.257% |

The spatial discrepancy persists with all-wave evolution.
At base 64³ the choice of representation has a larger
effect than the subcycle schedule at the tested time
resolution. The synchronous comparison includes the
coarse HJM approximation with its quantum pressure
disabled. It includes interface treatment differences
and does not determine their individual contributions.
The base-128 comparison includes both the representation
and the schedule. The numbers quantify a synthetic
periodic test at a fixed epoch. They do not calibrate
galaxy rotation-curve errors.

The six new HDF5 files total 1348025056 bytes. The job
wrote no backups. [Diagnostics](controls.json)
also include the interior, exterior, the spatial
interaction and both Fourier cuts.
