# SNRT CPU OpenMP and MPI optimization, 2026-12-20

Base source: `e78b0f57fae8e0488d9b5e2ee2fc62910b2f6d08`. The existing conservative face operator, FP64 closure tolerance, angular quadrature, and MPI rank-ordered reverse sums are retained.

- Compute CPU face flux directly from the angular donor tile with one OpenMP worksharing loop instead of repeatedly staging 256 faces. Parallelize moment/angle packing and the reverse moment channels while retaining summation order.
- Use active owned and ghost cell indices for the M_N halo field. The 128-column work array now scales with the current mesh, not the full AMR slot capacity. Parallelize halo pack/unpack and combine allocation validation and group activity collectives.
- On the CPU closure path solve each owned cell once. Communicate its raw moments, accepted dual cache and exceptional explicit replay to ghost cells. Forced CUDA and GPU-capable auto dispatch retain their existing closure path.
- Parallelize S_N halo preparation and ghost decoding, retaining the order of photon and energy-roundoff corrections, and combine interface-presence collectives.

## Measured CPU transport

Grammar normal queue, job 1795606 (baseline to first optimization) and job 1795642 (first optimization to owner closure, same node within each job). Periodic 16^3 cells, two conservative transport steps, FP64, default 384 quadrature nodes. The initial angular distributions are positive and mildly anisotropic with spatial modulation. Ten first-stage and eight second-stage same-layout comparisons were bitwise equal. Relative photon conservation error was at most 2.45e-15.

| Order | MPI x OMP | Final wall s | Speedup vs final 1x1 | Parallel efficiency |
|---|---:|---:|---:|---:|
| M2 | 1x1 | 3.028819 | 1.00 | 100% |
| M2 | 1x8 | 0.474658 | 6.38 | 79.8% |
| M2 | 2x4 | 0.565148 | 5.36 | 67.0% |
| M2 | 4x2 | 0.582520 | 5.20 | 65.0% |
| M5 | 1x1 | 13.800183 | 1.00 | 100% |
| M5 | 1x8 | 1.873890 | 7.36 | 92.1% |
| M5 | 2x4 | 1.907888 | 7.23 | 90.4% |
| M5 | 4x2 | 1.945807 | 7.09 | 88.7% |

The first optimization accelerated the M2 1x8 case 1.85x and the M5 1x8 case 1.26x. The owner closure independently improved M5 2x4 by 1.15x and 4x2 by 1.30x on the same node. These timings represent balanced transport; multi-node scaling and very sharp, highly localized beams were not measured.

A separate 4^3 stellar-source, live dust and CHIMES integration with 2 MPI x 4 OMP completed four steps for both the original and final M5 code. All printed photon and energy ledger values matched exactly. Maximum relative residuals were 2.881e-16 (photon) and 1.858e-16 (energy). Coupled M5 time was 37.930 s versus 37.338 s. The S_N integration also completed four steps with identical closure/transaction reports and total time 8.638 s versus 8.712 s; this small material-coupled fixture does not establish an S_N speedup.

Evidence directory: `/gpfs/kjhan/LRD_JWST/.rt-omp-mpi-IefR8Ruu/`, including `comparison.json`, `owner-comparison.json`, `integrated-comparison.json`, effective namelists, source patches, native benchmark driver and Slurm logs. Benchmark raw cell arrays were removed after comparison. The initial build OOM (1795579) occurred in the Intel compiler on `umuscl.kjhan.f90`, and the subsequent 48 GB build completed. S_N input was corrected to omit `snrt_moment_order` before the successful test. No large production simulation was launched.

The mixed-AMR test (job 1795680) had one level-3 oct on one of two ranks, with the other rank having no level-3 fine grid. Both versions completed three hydro steps and six M5 level transactions (levels 2 and 3), including illuminated fine cells. All printed photon and energy ledger values were identical; maximum relative residuals were 4.568e-16 and 1.533e-16, respectively. Coupled RT time was 37.463 s versus 37.081 s. Evidence: `amr-comparison.json`, `amr-effective.nml` and `verify-amr-local.sbatch` in the same run directory. The earlier refinement trial was terminated when smoothing expanded the requested region over the whole grid; the final trial retained one fine oct. All completed comparisons retained the logs and no simulation snapshots.

## Complete coarse-step timing (operator criterion, 2026-12-21)

Use wall seconds from `Time elapsed since last coarse step` for application-level performance comparisons at identical physical timestep, effective namelist, mesh and MPI/OpenMP allocation. The primary comparison below excludes the first source-dark step and measures the source-active coarse steps in the existing run logs. Transport-only timings remain diagnostic. No new simulation was required.

| Coupled test (2 MPI × 4 OMP) | Source-active steps | Baseline mean s/coarse step | Final mean s/coarse step | Time reduction |
|---|---:|---:|---:|---:|
| Uniform M5 (4³) | 3 | 12.913 | 12.707 | 1.60% |
| Mixed-AMR M5 (levels 2–3) | 2 | 19.145 | 18.965 | 0.94% |
| Uniform S_N (4³) | 3 | 2.753 | 2.777 | -0.85% |

Source-active per-step values (s) are 11.56, 11.73, 15.45 versus 11.36, 11.34, 15.42 for uniform M5; 20.99, 17.30 versus 20.66, 17.27 for mixed AMR; 2.50, 2.27, 3.49 versus 2.51, 2.28, 3.54 for S_N. Logs in the evidence directory are `baseline` and `owner` under `integrated/`, `amr-local/`, and `integrated-sn-valid/` respectively. Small integrated tests establish little application-level speedup; production-scale acceleration remains unmeasured.

The 48 pc dusty H II run 499030 reached its 48 h allocation limit before completing even one new coarse step after restart. Its level-8 radiation transaction completed in 87,304.800 s, but this is a level-local measurement. No complete new snapshot was written. The operator closeout is retained.
