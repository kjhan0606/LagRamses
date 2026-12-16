# MPI parent credits with unequal FDM wave substeps

Grammar 1765986 ran the fixed L6–L7 hydrodynamic and FDM test
with two MPI ranks. The script came from `d3945220`. The
executable was the verified CPU build 1765968 of `f848812e`.
The patch intersects an MPI ownership boundary. The scaled
wave seed velocities and independent wave Courant factor
constrain the fine timestep. Slurm reported exit 0.
The original input, executable and artifact checksums passed.
No snapshots or backups were written.

| Quantity | Measured result |
| --- | ---: |
| Accepted HJM parent steps | 4 |
| Accepted wave child steps | 8 |
| Half-drifts carrying nonzero remote parent credits | 16 of 16 |
| Faces with remote parent ownership per half-drift | 1536 |
| Unsigned remote mass transferred per half-drift, code units | 2.51e-10 to 3.09e-10 |
| Absolute difference between child intervals as a fraction of parent interval | 0.049 to 1.59 per cent |
| Maximum absolute half-drift mass residual / unsigned face exchange | 1.56e-11 |
| Maximum absolute parent-step mass residual / unsigned face exchange | 9.48e-12 |
| FDM and gas clock mismatches | 0 |

The sum of the two child intervals equals the accepted parent
interval to floating-point precision. Each child interval is
used for two wave half-drifts. The half-drift flux records
sum to the parent credit, and the parent update balances the
measured fine wave mass change. The result verifies both
constraints in one native execution on a fixed patch.
Quantitative force convergence in time and space is a
separate requirement for comparisons of galaxy accelerations.

[Clock and mass diagnostics](clock.json) and the
[effective namelist](hjm_wave/effective.nml) document the run.
