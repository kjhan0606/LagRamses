# Group 480 restart differences inside the original zoom selection

Grammar 1761087 at bb3d16bb used the [isolated site build](../../tools/g480_sites_build.sbatch) 1761079 at 9af23d4d. The [analysis](../../tools/g480_sites.py) verifies the original [parent masks](../g480_members_1758840/README.md) after shifting the grid by (−1, 26, −37) cells with periodic wrap. All 1,500,160 selected initial sites must occur once. The additional uninterrupted integration must reproduce the [full-box catalogue](../g480_id_pair_1761061/README.md) exactly for the selected particle states, including IDs and mesh levels.

Measure the largest periodic separation in L11 cell widths. Compare internal velocities after subtracting the regional mean independently in each branch. Compute the specific angular momentum as the mean cross product of centred position and velocity. Shape is the trace-free second moment of centred position. Divide each difference norm by its continuous counterpart. The inner union overlaps the virial intersection. These are early particle states in parent-selected regions, without a formed galaxy or gas. Reported velocities sample the code census stage.

## Results

All 17 mesh-level changes in the full box are outside the traced sites. In [the traced population](report.json) internal velocity changes by 0.04308%, specific angular momentum by 0.09135% and shape by 8.41e-7 in fractional norm. The maximum displacement is 0.000127 L11 cell widths.

The 599,040 virial-intersection sites show 0.03267% internal velocity and 0.05632% angular momentum differences. The 24,576 inner sites give 0.02174% and 0.04121%. This first resumed interval cannot bound drift through halo formation. Keep the strict replay failure. The trace files and site key remain at /gpfs/kjhan/RAR_QUMOND/runs/g480_sites_1761087. Decompress run.log.gz before checking the partial archive with sha256sum -c --ignore-missing artifacts.sha256.
