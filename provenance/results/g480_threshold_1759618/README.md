# Refinement sensitivity at fixed Group 480 initial conditions

The [baseline](../g480_series_1759522/README.md) and control use identical binaries, initial conditions, target lists and run parameters except for the particle count threshold. Grammar 1759618 at f5f122ef changed eight to four. The [effective namelist](effective.nml) applies the same particle mass cut in both runs. The control took 14 min 24 s. Every sample traced all 1,500,160 sites exactly once. All twelve mass censuses passed and no snapshots or backups were written. The [force histories](epochs.csv) refer to the initial mass lattice before collapse.

## Matched comparison

Grammar 1759619 compared all thirteen epochs. The two expansion clocks agree exactly, so [the interpolation sensitivity](../g480_match_1759546/README.md) does not enter here. At the final expansion factor 0.0270483113, compare the threshold-four field with the threshold-eight field using the same L10 block averages. Subtract the mean acceleration in each region before comparing the vectors. The shear is the symmetric trace-free gradient on the initial lattice. No fitted gain is removed from either difference in this table.

| Parent selection | Acceleration RMS difference | Relative shear norm | Torque angle |
|---|---:|---:|---:|
| Five-centre virial intersection | 0.16987% | 0.67030% | 0.04977° |
| Inner union | 0.03235% | 0.06042% | 0.01458° |

The torque angles concern the L10 averages. The [unresolved torque bounds](../g480_torque_1759477/README.md) exceed these angles. The small changes do not establish a resolved rotation of the physical spin.

[All paired results](comparison/threshold.csv) · [Grid and mass occupancy](comparison/occupancy.csv)

## Localization

Grammar 1759801 at c0a47b0d completed the [early check](../g480_impact_1759796/README.md) on all thirteen samples. At the last epoch 2,335 of 74,880 blocks in the virial intersection had at least one coarser force evaluation or fallback stencil. They accounted for 81.55% of the squared acceleration difference. All 3,072 inner blocks retained fine sampling in both runs at this epoch. A small change persists there. The gravitational field also depends on surrounding mass and earlier particle motion.

With threshold four, the final L11 grid count rises from 1,432,953 to 1,759,461. The fraction of the finest particles on the finest mesh across the entire box rises from 89.502% to 99.99999%. Coarser particles on that mesh also increase from 56,568 to 133,330. These counts cannot measure contamination within an evolved halo. Retain both settings as numerical controls until actual halo membership and radial forces are available.

[Block decomposition](impact/impact.csv) · [Source hashes](series.sha256)

Full data remain under /gpfs/kjhan/RAR_QUMOND in runs/g480_threshold_1759618, analysis/g480_thcomp_1759619 and analysis/g480_impact_1759801. The comparison and impact subdirectories preserve the two analysis manifests. The control run manifest includes external files.
