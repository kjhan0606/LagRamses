# Matched Group 434 QUMOND and Newtonian baryon-only control at z=85.87

The QUMOND checkpoint `../qumond_g434_adaptive_1765622` and Newtonian control `../g434_newton_restart_1766352` reached the same `a=0.0115111480418` at coarse step 72 on the same registered initial hierarchy. They use the same baryonic initial fields and phenomenological expansion. The control contains no CDM halo and must not be labeled a ΛCDM comparison. Neither run formed a star or sink by the checkpoint.

Grammar analysis 1766367 verified the two checkpoints, cosmological headers, force-law flags, level structure, grid coordinates, and leaf topology. It then compared the saved gas and gravity fields at matching leaf cells, weighted by cell volume. The `initial_zoom_mask` is the original ΛCDM target region, not a newly identified QUMOND galaxy. The reference is QUMOND and the candidate is the Newtonian baryon-only control. For a field `X`, `relative_rms_error` denotes `sqrt(sum(V |X_N-X_Q|^2)/sum(V |X_Q|^2))`, whereas `rms_ratio` denotes `sqrt(sum(V |X_N|^2)/sum(V |X_Q|^2))`. The density field in the comparison is the code density contrast `rho-1`, velocity and force are vectors, and internal energy is specific thermal energy.

| Initial zoom mask | Newtonian/QUMOND RMS | RMS difference / QUMOND RMS |
| --- | ---: | ---: |
| Density contrast | 0.5643 | 0.4463 |
| Velocity | 0.0722 | 0.9286 |
| Specific internal energy | 1.00021 | 0.000222 |
| Gravitational acceleration | 0.01187 | 0.9883 |

The outputs record 54,902,550 leaves inside the marked region and 17,103,910 elsewhere. The full per-region result, input manifests, exact source revision and job script are archived here. Different evolutions also lead to different final density fields, so the force RMS ratio is not an operator-only QUMOND enhancement evaluated on an identical final source. These are deterministic early-time field summaries, not uncertainties, rotation curves, galaxies, or a RAR measurement. The comparison does not establish AMR-boundary convergence or a population prediction. The target region was chosen in the ΛCDM parent and may not enclose the eventual QUMOND structures.

The longer QUMOND evolution and the separate CDM-containing ΛCDM run remain subject to their own output, stability and convergence checks. The raw matched checkpoints are preserved in `/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1765622` and `...1766352`. The comparison archive is `/gpfs/kjhan/RAR_QUMOND/analysis/g434_timestep_fields_1766367`.
