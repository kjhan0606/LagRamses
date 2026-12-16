# Measuring the thermal state of marked gas in Group 480

The [earlier comparison](../g480_temp_1763614/README.md) measured a 13.67 percent change in the whole-box mean T/μ when the expansion interval was halved. The [direction review](../rar_direction_20261216/thermal_review.md) calls for a check on the gas selected for refinement. This test precedes star formation and cannot validate core formation or a rotation curve.

The [build](../../tools/g480_region_build.sbatch) pins the solver to 56bc54a3 and retains the earlier pressure diagnostic. The first compilation 1763710 failed because the name tracer was already in use. Revision ee17520d renamed the local variable. Job 1763718 compiled and linked but failed the final checksum comparison against the pristine inventory file. Its dependent jobs were cancelled before starting. Revision f99fb5e3 checks the pristine source separately and reconstructs the expected diagnostic edit for byte comparison. The [new routine](../../tools/g480_region.inc) reads active leaves after cooling at the synchronized base step. It splits gas at passive scalar 18 greater than half the density. This evolving selection need not coincide with a fixed spatial aperture or with all gas that will enter the halo.

For each set of cells the routine integrates density, kinetic and internal energy densities, tracer density, squared density, internal energy density squared divided by density, and internal energy density times tracer fraction. The [analysis](../../tools/g480_region.py) computes mass-weighted mean and standard deviation of T/μ, density clumping and a continuous tracer-weighted mean for the entire volume. It checks the combined result against separate gas and tracer inventories, total energy, synchronized pressure and cooling records, and the previous run at each time step.

## Scheduled checks at 65b7d5a6

| Expansion subdivision | Preflight | Replay | Coarse steps |
|---|---:|---:|---:|
| Original | 1763739 | 1763743 | 4 |
| Two | 1763740 | 1763746 | 8 |
| Four | 1763741 | 1763747 | 16 |

Effective input paths for the three jobs are

- /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763743/zoom/effective.nml
- /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763746/zoom/effective.nml
- /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763747/zoom/effective.nml

Each replay requires a byte match to the preflight and previously used input deck. The preflights precede the original replay. Both shorter steps depend on that replay and the finest also requires 1763624. Job 1763748 compares successive signed changes at four matching expansion factors. A decrease alone would not establish convergence. Check reversals, absolute differences and changes in the selected mass fraction.

Each replay uses eight Grammar CPU ranks and 192 GiB with three hours allowed. The z=99 Group 480 L8–11 inputs use adaptive refinement through L12, FFTW on the base grid and abort on multigrid failure, MUSCL HLLC and pressure correction, cooling and heating with the proper clock, and stellar enrichment channels. No births are expected. Sinks and AGN are off during this test. Dust and radiation transport are disabled. No outputs or backups are expected. The only scheduled output is beyond the integration at a=1.1 with tout=1e100 and foutput=fbackup=1e9. Allow 256 MiB for diagnostics per replay. Free space was 190,218,061,742,080 bytes at planning time.

Grammar build 1763735 and the three preflights succeeded. The smallest available space recorded in preflight was 190,175,934,152,704 bytes. The [build digest](binary.sha256) and individual preflight manifests allow verification of the staged inputs. No temperature result follows from preflight alone.
