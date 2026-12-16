# Group 480 with four subdivisions of each expansion interval

Grammar 1763624 completed 16 coarse steps and 64 fine steps in 45 min 45 s using 418ca3ca. The [effective input](zoom/effective.nml) at /gpfs/kjhan/RAR_QUMOND/runs/g480_quarter_1763624/zoom/effective.nml matched [preflight 1763623](../g480_quarter_1763623/README.md). The adaptive L12 ceiling, L11 initial conditions and HLLC solver match the reference. The longer remap period prevents scheduled redistribution within the trial. No dumps or backups were written.

Across 128 calls with 1,150,885,163 leaf visits, [pressure correction](zoom/pressure_summary.csv) replaced 227,038 nonpositive intermediate states. No nonpositive state remained immediately after replacement. The corrections added 1.0542 × 10⁵⁵ erg over all updates and removed zero. The [final comparison interval](zoom/epochs.csv) had a corrected volume-time fraction of 0.318 percent compared with 13.46 percent in the original run. The ratio of gross correction energy to gross thermal work in that interval fell from 2.797 to 0.0646.

See the [temperature comparison](../g480_temp_1763628/README.md) and [source budget](../g480_budget_1763768/README.md). Verify retained files with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256`.
