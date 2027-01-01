# G451 dark matter counts across the first restart

The two common-input ΛCDM runs use build 1911552 to read GRAFIC at
levels 12 and 13. The submitted restart planner copied the executable
from its parent run and later required the log entry
`RAR_LCDM_RESTORED_DM_V1`. Build 1911552 lacks this entry. In the
[small restart test](../g451_stellar_lcdm_1919421/) its text header
reported zero dark matter particles while the HDF5 data contained 960.

The [new planner](../../tools/g451_l13_restart.sbatch) reads the first
HDF5 checkpoint with build 1897471. This build restored all 960 particles
in the [live control](../g451_live_epoch_check_1899696/summary.json).
The [build manifests](../../tools/g451_lcdm_restart.sha256) identify
both executables. The restart build also differs in initial refinement
and stellar runtime objects. Both resolutions now use the same restart
build. Each subsequent restart checks its parent's binary and proof.
The [resolution analysis](../../tools/g451_ic_resolution.py) verifies
the transition at both resolutions and checks every intermediate output.
The original stellar sampler remains in both builds. The Philox variant
is confined to the earlier sampling experiments.

The [selection replay](selection.log) exercised the shell branch with
the two initial readers and a simulated intermediate parent for each.
It checked executable selection without starting RAMSES. The [unit
tests](tests.log) also reject a changed executable or proof on a later
leg. A production restart still requires the first cosmological outputs.

The [replacement table](replacement.psv) records ten waiting jobs.
Job 1919460 waits directly for the high-resolution writers 1915476 and
1915477. Job 1919454 waits for the comparison of both resolutions in
1915730. Job 1919472 follows the first RAR registrar 1919470.
The four writers, their initial conditions and their output schedules
were unchanged. The replacement jobs register later work under the
existing memory, time and free-space limits.
