# Group 480 stopping conditions during the first resumed interval

The [previous test](../g480_tight_1760953/README.md) requested a relative tolerance of 1e-6. The strict analysis rejected the reported residuals. This diagnostic separates the original solver's two stopping criteria and tests the energy reference at the first resumed report.

Grammar 1761030 uses [an isolated build](../../tools/g480_mg_build.sbatch) at e3eb423f from source 9caad937. It compares the two source files to build 1760805 before inserting rank-one writes. The multigrid write follows the iteration loop. The energy write precedes the initial energy test. Neither changes the stopping rule.

Grammar 1761041 uses [the archived restart configuration](effective.nml) and the same eight ranks with the retained HDF5 dump from 1760953. The [audit](../../tools/g480_mg_restart.py) compares every reported solve, the census and the printed energy row to the earlier restarted branch. It recomputes both criteria from logged norms. This checks instrumentation fidelity on the resumed branch only. Continuous and resumed particle trajectories remain to be compared by identity.

## Results

The [ten solves](report.json) all passed the absolute stopping condition. Three also passed the relative condition (both L9 solves and the middle L10 solve). The remaining seven stopped on the absolute condition alone, including all five L11 solves. Their L11 relative errors range from 2.875e-6 to 5.366e-6. No solve reached the iteration limit. Every printed solve, energy line and census matched the previous restart. This explains the relative threshold failure without establishing the cause of any particle differences.

The energy reference and accumulated expansion integral both read zero immediately before the first resumed energy report. In patch/cuRamses/update_time.f90 the zero reference initializes the total and sets econs to zero. Thus the reported zero cannot establish conservation across the checkpoint. A physically meaningful comparison requires a common reference and integration history.

Decompress run.log.gz before checking artifacts.sha256. The [instrumentation](build/trace.txt) and build manifest are included. Use --ignore-missing for the partial build archive.
