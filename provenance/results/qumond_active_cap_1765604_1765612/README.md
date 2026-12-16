# Evolution on a newly occupied level after a QUMOND restart

On Grammar, four MPI ranks restarted a completed, level-5-cap
checkpoint at coarse step 4 with the level cap raised to 6. Both
arms used a common supercomoving timestep cap of 0.01. The fixture
retained the cosmological gas, cooling, and stellar source switch.
Its birth threshold suppressed physical star formation and the
sink module was disabled for the test. The level-5 gas mass cutoff
was 0.9 in units of the reference cell mass. The original cap
prevented that cutoff from creating a level-6 cell before restart.

The first regrid after restart increased the leaf count from
1,037 to 2,262. The saved step-eight endpoint has 288 active level-6
leaves. Synchronized updates 4 through 8 completed, including
gravity solves on the new hierarchy after its creation. The
maximum Poisson residual was 9.969e-10 and the relative difference
in total gas mass between snapshots was 2.22e-16. The sampled
conserved variables, gas internal energies, and potentials and
accelerations are finite with positive gas density and internal
energy. The saved step-eight source generation agrees with its
coarse step and no physical particles were present.

At a cap of 0.05, job 1765600 refined and evolved the mesh but
stopped at step 8 due to four cells with negative raw internal
energy on level 6. The run with the lower cap, job 1765604 at
`1be2b70d`, finished both evolutions and wrote the three planned
small verification snapshots with zero backups. Its initial
postprocessor failed on a malformed multi-context file statement.
Job 1765612 at `d489c463` checked the existing outputs and logs
without rerunning the evolution.

This is a pre-birth validation of the regrid and subsequent
gravity-gas update. It leaves production-scale memory, late
collapse, and runs with physical sinks outside its scope.

[Postprocessing result](summary.json) · [Output policy](storage.txt)
