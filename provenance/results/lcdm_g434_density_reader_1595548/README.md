# Group 434 ΛCDM gas initialization on the AMR grid

Grammar job `1595548` completed with exit code `0:0` in 19 min 16 s on `grammar008`. The eight MPI ranks read gas and CDM from the [two-fluid level-12 MUSIC initial conditions](../lcdm_g434_multifluid_l12_1594575/README.md) at redshift 49. The calculation used the density diagnostic in lagRamses revision `632d466645a66dabb79f8349cd7a8b0224cbeefa`. It used the Newtonian FFTW base solver and fine-level multigrid, with cooling, enrichment and stellar and AGN feedback disabled for this initialization test. [Effective namelist](effective.nml) · [Slurm accounting](slurm_accounting.txt) · [Raw log](run.log)

## Final initialization pass

The floor was 0.0156513333 in units of the background total matter density, or 10% of the background baryon density. The code applies the floor to positive subthreshold densities as well as to nonpositive ones. The initial mesh counts refer to the hierarchy reported before time evolution. [Per-level floor log](density_floor_final_pass.txt)

| Level | Initial AMR grids | Pre-floor minimum in code units | Active cells floored | Leaf cells floored |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 2,097,152 | 0.0409803 | 0 | 0 |
| 9 | 34,953 | 0.0517358 | 0 | 0 |
| 10 | 157,866 | 0.0286710 | 0 | 0 |
| 11 | 884,114 | −0.0159254 | 7 | 4 |
| 12 | 5,759,525 | −0.0625139 | 262 | 262 |

At level 12, the 262 cells account for 5.69 cells per million among 46,076,200 initial leaves. Summing the eight rank counts gives 64,632,422 initialized particles across the box. This includes coarse and fine particles and does not measure the high-resolution particle count of the evolved target halo.

The immediate increase in mass on the final initialization leaves is bounded by the count per level times the difference between the floor and that level's pre-floor minimum, times the level's cell volume and the comoving background matter density. From the 25 Mpc/h box and the lagRamses unit conversions, this gives bounds of about 2.98 × 10⁴ and 6.05 × 10⁵ solar masses at levels 11 and 12, respectively. The total bound of 6.35 × 10⁵ solar masses is for the direct density correction on those leaves. The log does not locate them or measure their effect on pressure, subsequent refinement or the target halo. [Raw-array check for comparison](../lcdm_g434_ic_scalars_1595547/README.md)

## First time step and output

The run advanced through eight finest-grid substeps and ended at the first recorded main step, with scale factor 0.02216 (redshift about 44.1). The terminal log reports 6,936,111 grids at level 12, 20.4% more than at initialization, even with `ic_refmap_fixed=.true.`. The configuration preserves the input refinement map but does not hold all grid counts fixed. The level-8 FFT completed and there were no fine multigrid failure messages. All 18 NaN diagnostic lines report zero counts in every field. The diagnostic ran with no snapshots or backups. This is a successful short initialization test of the specified ΛCDM case. It leaves the evolved halo, gas thermodynamics with cooling and feedback, and force convergence at the observed radii untested.

The effective namelist on the cluster is `/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_l12_density_reader_1595548/effective.nml`. The cluster retains the executable referenced by [input checksums](inputs.sha256). The archive preserves the effective settings, logs and manifests. No raw RAMSES outputs were available for cleanup.

## Why the grid count increases with the fixed input map

In solver revision `632d466`, the fixed-map branch of `poisson_refine` flags parent cells that already have a child grid (`son > 0`). The density-based map is bypassed. In the same revision, `flag_fine` still applies the proper-nesting buffer, adds the flags from `poisson_refine`, and runs `smooth_fine` another `nexpand` times. Here `nexpand=1`. The extra pass considers the neighbors of flagged cells, including the newly preserved parents. The next refinement pass may create their children. This explains how the fixed-map mode allows growth without a new density threshold or a fresh read of the initial map. The aggregate log has no per-flag provenance, so it cannot attribute the observed increase to a particular buffer or identify the newly refined positions.

| Level | Grids before the step | Grids at the first main step | Change |
| ---: | ---: | ---: | ---: |
| 8 | 2,097,152 | 2,097,152 | 0 |
| 9 | 34,953 | 43,246 | +8,293 |
| 10 | 157,866 | 181,861 | +23,995 |
| 11 | 884,114 | 1,045,805 | +161,691 |
| 12 | 5,759,525 | 6,936,111 | +1,176,586 |

The global count over levels 8–12 rose from 8,933,610 to 10,304,175 (+15.34%). The `RAR_AMR_MAP` counters are local to MPI rank 0. They should not be compared as raw totals against `Level ... has ... grids` or the GRAFIC rectangle counts. The maximum resident memory reported by Slurm for a solver task was 6,971,376 KiB. Neither that value nor the aggregate grid count measures the spatial coverage of the finest particles. For a production zoom, assess both grid capacity per rank and the spatial overlap of the refinement region with fine and coarse particles in a saved state. The earlier [Group 205 spatial audit](../../zoom_group205_multifluid_preparation_2026-11-10.md) establishes a method for this check.
