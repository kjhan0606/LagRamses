# Uniform HJM first-interval failure

Grammar job 1767580 initialized the uniform L8 FDM density and unwrapped action with quantum pressure. RAMSES exited normally but the clock audit failed. The native RAR_FDM_CLOCK_V1 row gives an FDM interval of zero and a positive gas interval of 0.0017817397024916283 in supercomoving time. No snapshots or backups were requested. This state cannot validate HJM evolution.

The uniform no-PIC wave path advances after newdt_fine, whereas its HJM counterpart was excluded from that path and called fdm_step before the new timestep was selected. The next build routes both representations through the same newly selected timestep for uniform no-PIC evolution. The identical gate must pass before the z95 comparison.
