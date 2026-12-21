# QUMOND force prediction after AMR changes

The production setup enables stellar source updates from the first step.
Even when no stars or sinks exist and no gas density changes during this
update, the previous implementation discarded the remapped potential
increments. The optional RAR_QUMOND_REGRID_GAS_HISTORY switch lets a
subsequent solve use those increments once as its initial guess. It
requires both the remapping and secant options. All ranks must agree
that the refresh has the same time, identical gas density and no particles
or sinks. Both fields are still solved to the original residual tolerance.
The new switch defaults to off.

Grammar build 1804913 used source e4532378 and passed the two fixed-epoch
tests with FFT preconditioning off and on. The first column of each
iteration comparison uses the usual zoom solver settings. The second
enables spatial remapping and the existing secant option. The third also
enables reuse across unchanged stellar source updates. All three use the
same executable and identical inputs within each experiment.

## A dense gas test with active stellar and AGN modules

The small periodic test starts at z = 49 and uses refinements from level
3 through at most level 10. It uses the dense test ICs, cooling and
enrichment tables of job 1804892. The test has a different box, density
field and star formation parameters from Group 451. No production job was
altered. Internal energy density below is in code units.

* 1804990 used LLF. After five updates, four cells on level 6 developed
  negative internal energy during the next update. The run stopped.
* 1805002 used HLLC with slope_type = 1, as in the Group 451 zoom. The
  failure recurred at the same step. The minimum was −2.876e−7.
* 1805007 reduced the timestep cap from 0.0425 to 0.010625. The run
  failed on update 26. The [native half-kick records](1805007/gravity_kicks_00025_rank00002.tsv)
  contain all 64 distinct level-6 leaves on the affected rank. Before the
  kick, four already had negative E − |p|²/(2ρ), with minimum −2.6594e−8.
  The maximum absolute change in this quantity across the kick was
  1.735e−18. The failure precedes that kick and the subsequent cooling.
  Further flux diagnostics are needed to identify the responsible faces.
* [1805016](1805016/result.json) compared five updates through the last
  successful state at the original cap. The three iteration totals were
  86, 87 and 87. The largest volume-weighted relative L2 acceleration
  difference from the first run was 6.99e−10.
* [1805017](1805017/result.json) used piecewise constant hydro reconstruction
  (slope_type = 0) at the smaller cap. All three runs completed 32 updates.
  Iteration counts were 349, 350 and 349. The largest local acceleration
  error divided by the rms acceleration was 1.48e−8. Each run had one
  grid change. The extra numerical diffusion of first-order reconstruction
  needs evaluation before it can inform a production choice.

The two successful comparisons verified the identity of the leaf geometry
at every field publication. Every relative Poisson residual was below
1e−9. These tests compare numerical trajectories against a reference
solver and cannot establish the absolute spatial error of the force.

## Repeated refinement

In four-rank tests with stellar source updates, the particle cloud
width is 0.125 in box units, appropriate for the level-3 base mesh.
Runs 1805037 and 1805039 stopped during initialization because the
launcher inherited a width from the much finer production mesh.
The reruns restored the width of the original four-rank test.
These LLF tests include cooling, metals and stellar feedback. They
omit sinks and use thresholds chosen to probe the change in sources.

In the [pre-stellar case](1805043/result.json), seven mesh changes in
eight updates supplied six predictions before the end of the run.
The totals were 220, 220 and 218 iterations. The largest local
acceleration difference divided by the reference rms was 1.81e−9.
This small iteration difference does not justify changing the running
or scheduled zoom integrations. Their cost depends on the frequency
of regridding and the conditioning of both Poisson solves at high
resolution.

In the [stellar case](1805044/result.json) 33 particles appeared on the
first update. The total reached 335 after eight updates. The solver
discarded every increment across the seven changes of mesh. Iteration
totals were 338, 339 and 339. No benefit was measured for this case.

The per-job input and output manifests refer to the original files in
`/gpfs/kjhan/RAR_QUMOND/runs/zoom_gas_predictor_JOBID`. Each folder
records the exact script revision and the effective namelist used in
the corresponding run. Every test used noutput = 1 with aout = 1.1,
tout = 1e100 and foutput = fbackup = 1e9. No new snapshots were required.
