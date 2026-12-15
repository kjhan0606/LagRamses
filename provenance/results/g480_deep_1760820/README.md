# Early Group 480 evolution with an L17 ceiling

Grammar 1760820 at e08de799 completed in 4 min 15 s. The [build](../g480_build_1760805/README.md) distinguishes the highest initial mass level L11 from the [adaptive upper limit](effective.nml) L17. The input phase-space signature matches the original L11 reader. All 1,500,160 marked sites were present once. Both censuses preserve the original 30,465,513 particles and unit total mass. No dumps or backups were produced.

The [run log](run.log.gz) reports the same L8 through L11 census rows at steps one and two as the [L11 control](../g480_evolve_1758757/README.md). Of 12,923,168 finest-mass particles, 11,591,425 and 11,592,191 occupied L11 at the two epochs. The remaining finest particles occupied L10. The L12 through L17 census rows are empty. The highest multigrid solve was L11, the peak iteration count was 11 of 100 and the maximum reported residual was 8.944 × 10⁻⁵. See the [step record](evolution.json).

The run verifies initialization and two steps with the higher ceiling. It cannot validate the L12–L17 force or the late halo. The 64-step calculation 1760858 starts from the same ICs and tests whether deeper levels populate during growth.

The original directory is /gpfs/kjhan/RAR_QUMOND/runs/g480_deep_1760820. Use `sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256` for the retained files. The log hash refers to its decompressed contents.
