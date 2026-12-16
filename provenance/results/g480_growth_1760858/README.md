# Group 480 growth through 64 coarse intervals

Grammar job 1760858 ran for 2 h 33 min 21 s at 74096751 with the [L11 total-matter initial conditions](../g480_ic_1758457/README.md) and [L17 adaptive ceiling](../g480_deep_1760820/README.md). The effective configuration used eight ranks, a base FFT solve, adaptive refinement and no gas or modified gravity. The checks require the FFT enable and completion markers, preserved initial signature and baryon header, finite diagnostics, no reported nonconvergence and exactly one initial visit to each of 1,500,160 traced sites. No snapshots or backups were generated.

All 64 [mass censuses](evolution.json) retain 30,465,513 particles and unit box mass. The first two reproduce the control counts and expansion factors. The last census has a = 0.09767214 and reported energy diagnostic −1.99 × 10⁻⁵. The largest reported multigrid error is 9.992 × 10⁻⁵ under a 10⁻⁴ tolerance. The peak iteration count is 11 of 100. These checks concern numerical execution. They do not measure force convergence in the final halo.

The highest reported solve reaches L17. Two late log entries at L17 report three iterations with residuals 1.743 × 10⁻⁵ and 2.901 × 10⁻⁶. The highest level occupied by particles at any of the 64 census times is L16. Discrete occupancy cannot exclude finer solves between censuses. The [depth table](../g480_depth_1761377/depth.csv) quantifies the distinction between mesh level and particle mass level.

The original run is /gpfs/kjhan/RAR_QUMOND/runs/g480_growth_1760858. The log, executable and target file remain there. Verify retained files with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256`.
