# Preserving the L11 shell at particle initialization

The [matched controls](peak_tier_control_2026-12-21.md) exposed a
problem in the adaptive ΛCDM input path. The L11 run loaded the
expected 851,393 L11 grids. The L14 run at the same location
originally loaded only 11,925 L11 grids. The
[failed mesh log](results/peak_tier_first_l_1800083/mesh.log)
shows that the grid count subsequently rose to 851,393, but that
happened after the code had assigned CDM masses to the particles.

The missing 839,468 grids account for the deficit of 5,876,276
particles exactly. Each split replaces one particle with eight.
The failed calculation had 28,455,050 particles. We exclude this
run from the science comparison and preserve the failed check.

## Initialization change

In the original path, init_flow projects fine hydro variables onto
the coarse levels before the code flags the next refinement. For a
nested mask, a flag at L10 asks for L11 children. An L11 flag asks
for L12 grandchildren. Averaging those flags upwards can remove
the wide region that should stop at L11. The flags do not represent
a single conserved field across all levels.

[Build 1800178](results/peak_tier_mapbuild_1800178/) reproduced
the original executable byte for byte, then replaced init_refine.o
alone. The [change](../patch/cuRamses/init_refine.f90) is opt-in.
With RAR_GRAFIC_INIT_REFMAP=1 the fresh GRAFIC hydro run reads
ic_refmap during initial flagging. It restores ivar_refine = 18
before refinement at every level. This preserves the adaptive
evolution and stellar birth rules. The [job](tools/peak_tier_first.sh)
checks the six restorations from L9 to L14.

Grammar 1800180 used revision a93e4623 and
`/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_JOpyT2iy/effective.nml`.
The namelist and GRAFIC fields match job 1800083. The run requested
eight MPI tasks with 32 GiB each. One step at z = 99 cannot reach
the dummy output at a = 1.1 or t = 10¹⁰⁰. With noutput = 1 and
foutput = fbackup = 10⁹ we expect no snapshots or backups.
A full dump would occupy about 7–12 GiB. The diagnostics have an
8 GiB allowance and the initial free space was 84.3 TB.

## Startup results and a remaining loss of resolution

All four runs below reached a = 0.01000222816632185 without a snapshot
or backup. The error column compares the gas mass in the finest mask
with its integral in the initial conditions. The mask volumes differ
between resolutions.

| Model | Input level | Job | Initial L11 grids | Total CDM | Relative mask error |
|---|---:|---:|---:|---:|---:|
| QUMOND | 11 | [1800127](results/peak_tier_first_q_1800127/checked.json) | 778,272 | 0 | 2.43 × 10⁻⁸ |
| QUMOND | 14 | [1800082](results/peak_tier_first_q_1800082/checked.json) | 778,272 | 0 | 2.43 × 10⁻⁸ |
| ΛCDM | 11 | [1800128](results/peak_tier_first_l_1800128/summary.json) | 851,393 | 24,032,317 | 8.88 × 10⁻¹⁶ |
| ΛCDM | 14 | [1800180](results/peak_tier_first_l_1800180/summary.json) | 851,393 | 34,331,326 | 2.66 × 10⁻¹⁵ |

The L14 ΛCDM reader now starts with 9,738,824 particles on L14
and reproduces every predicted level count. The phase-space
inventory passes the checks on CDM mass and particle counts.
QUMOND's maximum relative field residual is 9.79 × 10⁻¹⁰ or less.
This is a solver diagnostic. It gives no bound on the local force
error at the boundaries.

**Do not release the long nested run yet.** The
[mesh after the first step](results/peak_tier_first_l_1800180/mesh.log)
has only 12,091 L11 grids. The startup audit checks the initial
hierarchy and the CDM inventory. It does not check the ongoing
spatial coverage of the wide region. The original step and the
corrected step therefore fail in different places. The recovered
mass classes alone do not guarantee that the gas and gravity grids
follow these particles.

Test the evolution rule separately. The current ΛCDM refinement
path uses a binary passive field and a single CDM mass cut that
selects the finest mass class. An intermediate shell needs its
own coverage criterion. Check the L11 cells at the selected
positions before and after regridding and preserve the L14 stellar
birth mask. Check the CDM mass classes, time steps and gravity after
each change. A count at L11 alone cannot establish spatial coverage.

## Thermal update

[Grammar 1800187](results/peak_tier_heat_1800187/summary.json)
and [1800199](results/peak_tier_heat_1800199/summary.json)
checked each occupied level. The largest relative difference between
the applied energy change and the heating term was below 1.3 × 10⁻¹².
At L14 the logs count 32,484,656 QUMOND and 34,331,326 ΛCDM updates.

The clocks and thermal changes are reported separately. The models
share a final scale factor but the QUMOND proper-time interval is
2.53 times longer. At L11 the temperatures divided by mean molecular
weight increase by 0.01058 K and 0.01062 K in QUMOND and ΛCDM.
The ΛCDM estimate from subtracting total box energies differs by
0.20 per cent from the sum of cell increments. We therefore use the
latter and compare the changes directly with the heating terms.
This tests accounting over a single early interval and cannot establish
cooling convergence through collapse.

The L14 patch is still a numerical test. The [parent trajectories](peak_z9_parent_pair_2026-12-21.md)
show that the patch misses part of the origin of the material in the
inner aperture. Use the measured source volumes when designing the
next zoom, and measure any contribution from coarse particles after
evolution. The AMR force accuracy must be tested locally.

The archived ΛCDM executable links update_time.o from build 1760792.
Its format 779 prints epot_tot under Ekin_tot and ekin_tot under
Epop_tot. The negative entry in the first field is the potential
energy. The current source has the labels in the correct order.
We use the inventory and per-level thermal records for the checks
below. No stellar or AGN response can be measured at this step.
