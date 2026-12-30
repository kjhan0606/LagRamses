# G451 at fixed expansion factor on 8 and 32 MPI ranks

The first [failed conversion](../../g451_mpi_restart.md#why-the-first-32-rank-job-aborted) left the writer count in the stellar record inconsistent with the HDF5 header. Two new runs read the same original eight-rank ΛCDM checkpoint directly. They agree exactly on all eight quantities sampled before gravity synchronization. After the solve, changing rank count has a much smaller effect on the radial acceleration than refreshing the saved gravity field.

## What was held fixed

Jobs [1900109](../g451_force_clock_1900109/) and [1900197](../g451_force_clock_1900197/) restarted step 572 from `g451_extend_l_1804770/output_00003/data_00003.h5` at z = 58.83220276. Both reported 51,043,042 dark matter particles. There were no stars or black holes. The 32-rank run rebuilt the domains in memory. Each job advanced one step without a new snapshot or backup. The [instrumented build](../g451_force_clock_build_1900059/) sampled the same leaves twice at a = 0.01671340772891733, before removing the old gravity half kick and after applying the new one. The original time step and scale factor matched across both runs.

The checkpoint writer runs before the next Poisson solve. The [comparison](../../tools/g451_force_clock_pair.py) therefore separates two effects. The refresh column gives log₁₀(g₈,updated / g₈,saved). The rank column gives log₁₀(g₃₂,updated / g₈,updated). Each g is the median inward acceleration over 64 azimuths after subtracting the acceleration of the central cell. We use the same centres, angular momentum axes and bulk velocities as in [1899844](../g451_pair_update_1899844/). Both frames sample ΛCDM gas. The second frame uses the position of the QUMOND peak. These jobs did not evolve QUMOND.

## Radial forces at the ΛCDM gas peak

| Proper radius (kpc) | Distinct cells | Refresh (dex) | Rank change (dex) | Change in mean gas vφ from rank change (km/s) |
| ---: | ---: | ---: | ---: | ---: |
| 0.25 | 16 | −2.621 × 10⁻³ | −7.59 × 10⁻¹⁰ | −5.20 × 10⁻¹³ |
| 0.50 | 28 | +4.771 × 10⁻⁴ | −6.74 × 10⁻¹⁰ | +2.53 × 10⁻¹³ |
| 1 | 48 | +1.203 × 10⁻³ | −1.26 × 10⁻⁹ | +8.66 × 10⁻¹³ |
| 2 | 64 | +9.436 × 10⁻⁴ | −6.99 × 10⁻¹⁰ | +5.33 × 10⁻¹² |
| 4 | 64 | +7.606 × 10⁻⁴ | −3.99 × 10⁻¹⁰ | +1.48 × 10⁻¹² |
| 8 | 64 | +9.595 × 10⁻⁴ | −7.97 × 10⁻¹⁰ | +9.83 × 10⁻¹³ |

The innermost radius is less than two cell widths (one cell spans 0.151 kpc), so the summary excludes it from the force extrema. In the second frame, only the 2 and 4 kpc rings have positive median inward acceleration. Their maximum absolute rank difference is 8.67 × 10⁻⁸ dex. The [full table](paired.csv) keeps signed acceleration in m/s² and leaves logarithms blank where undefined.

No ring in either frame changes force sign or passes the test for dominant rotation. The test requires the absolute density-weighted mean vφ to exceed both the radial rms speed and the azimuthal velocity dispersion. The speed √(Rg) describes the measured force where g is positive. The gas velocities come from the momentum and density fields. These pre-stellar measurements cannot establish a galaxy rotation curve or long-term convergence.

## Independent checks

* The [sampling script](../../tools/g451_force_points.py) combines the two sets of rings with 512 random leaves per level from levels 8 through 12, sampled without replacement with seed 451572. This gives 3,138 distinct leaves. Across levels the largest relative L₂ change in the acceleration vector was 2.47 × 10⁻⁷ between ranks. The change on refresh was 0.00162 to 0.00178.
* Analysis job 1900143 required exact agreement with every stored gas value and stopped. Both MPI runs match the stored density and all three accelerations exactly. For gas momentum and total energy, 1,245 values differ from storage by at most two units in the last place. Both rank counts give the same pre-update arrays. [Job 1900191](../g451_force_clock_check_1900191/) and job 1900233 enforce exact density and force, matching signs and a bound of two units for momentum and energy.
* The [checks](../../tools/g451_force_clock_check.py) verify Δp = ρ Δt_old (f_new − f_old)/2 and preservation of internal energy. The largest momentum residual divided by the local scale is 2.12 × 10⁻¹⁶. The largest change in internal energy divided by total energy is 6.50 × 10⁻¹⁶.
* The first post-step record was compared with the corresponding [uninstrumented controls](../g451_l4_check_1897595/). Two of the 33 printed values on eight ranks and four on 32 ranks differ. The maximum absolute differences in code units are 9.99 × 10⁻¹⁶ and 6.94 × 10⁻¹⁸ respectively. Both comparisons pass the specified relative and absolute tolerances of 10⁻¹¹ and 10⁻²⁰. See [report.json](report.json), [rings8.csv](rings8.csv) and [rings32.csv](rings32.csv).
