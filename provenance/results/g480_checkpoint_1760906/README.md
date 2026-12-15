# Group 480 same-rank HDF5 restart at early expansion

Grammar 1760906 used revision 194d9cb2 with the [adaptive build](../g480_build_1760805/README.md) at eight MPI ranks for both integrations. The [first configuration](effective.nml) requested a single reachable output at a ≥ 0.0204 without adjusting the integration step. The [restart configuration](resume/effective.nml) points to this snapshot and requests no reachable outputs. Both stop at coarse step two.

The [checkpoint](checkpoint.json) at a = 0.020509590931812885 is 3,637,904,424 bytes. The [test](../../tools/g480_checkpoint.py) checked all 30,465,513 IDs for exactly one occurrence, verified the mass counts and unit code mass, and required finite positions inside the periodic box, finite velocities and valid particle levels. The two uninterrupted censuses match the [no-output control](../g480_deep_1760820/README.md). The original checkpoint is retained at /gpfs/kjhan/RAR_QUMOND/runs/g480_checkpoint_1760906/output_00001/data_00001.h5.


## Failed replay

Both runs reached a = 0.021032077850467581. The strict comparison failed. In the [continuous log](run.log.gz) and [restart log](resume/run.log.gz) the first post-dump L8 FFT and displayed L9 and L10 residuals agree. The first L11 solve took 7 iterations to 7.049e-5 continuously and 11 to 9.255e-5 after reload. Both started that interval with 1,451,234 L11 grids. The final L11 grid counts agree at 1,450,039. Equal counts cannot establish identical topology. The restart deliberately rebuilds multigrid boundaries without a checkpoint potential seed (patch/lagRamses/init_poisson.f90). The logs do not isolate the cause.

[Restart minus continuous counts](replay.json) on mesh levels 9, 10 and 11 are +1, −4, +3 for mass class 10 and 0, +3, −3 for class 11. At least seven particle assignments differ. Each mass class total is unchanged. The printed potential and kinetic energies agree, but econs is 0 on the first resumed report and 1.46e-6 continuously. The update_time routine explicitly reports zero on initializing its energy reference. Compare with a common reference and expansion integral before interpreting this difference as energy drift.

Keep the strict failure. Test the first resumed force and particle updates by ID with tighter solver tolerance and a matched uninterrupted control before relying on restarts for a long integration. This early dark matter test provides no gravity-law discrimination.
