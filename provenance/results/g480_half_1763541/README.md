# Shorter expansion intervals in the Group 480 startup

Grammar 1763541 used a755e7e2 and matched the [preflight](../g480_half_1763537/README.md) at /gpfs/kjhan/RAR_QUMOND/runs/g480_half_1763541/zoom/effective.nml. The same pressure diagnostic, gas fields, stellar tables and L11 initial geometry as [the reference](../g480_pfix_run_1763411/README.md) evolved for eight coarse steps with the expansion limit reduced from 0.1 to 0.05064113. There were no dumps or backups.

The [comparison](zoom/epochs.csv) joins consecutive pairs of updates to the first four reference intervals. It checks actual endpoint scale factors and interval lengths. Each changed leaf contributes its comoving volume times proper step duration to the affected fraction. Integrated correction energies count each update once. The entire box has the same spatial bounds in both runs. The refined portion may change with the adaptive mesh.

## Whole-box measurements

| Interval | Affected fraction, original | Shorter | Correction / gross thermal work, original | Shorter |
|---|---:|---:|---:|---:|
| 1 | 0.1045% | 0.000164% | 0.01810 | 0.0000342 |
| 2 | 2.122% | 0.08582% | 0.3266 | 0.01494 |
| 3 | 7.011% | 0.9726% | 1.215 | 0.1824 |
| 4 | 13.462% | 3.693% | 2.797 | 0.8244 |

All four endpoint ratios agree within 0.1 ppm in scale factor and the durations within 0.4 ppm. The smaller steps reduce net added energy in every interval. In the fourth interval it decreases from 5.746 × 10⁵⁶ to 1.304 × 10⁵⁶ erg. Across eight steps the [diagnostic](zoom/pressure_summary.csv) records 1,639,642 replacements in 574,837,035 leaf updates and zero nonpositive internal energies after replacement. Counts depend on the number of visits. The comparison above weights updates by volume and time. The affected fraction still rises substantially within the shorter-step run.

The thermal source magnitude also changes. The two integrations can have different adaptive meshes and fluid trajectories. This test does not attribute the thermal difference exclusively to the pressure correction. Verify compact files with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256`.
