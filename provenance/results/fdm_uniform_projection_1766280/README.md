# Finer uniform reference for the FDM composite AMR residual

Grammar 1766280 reran the uniform 128³ model and added a
uniform 256³ model with the same sampled physical modes
and 13 accepted parent intervals. Both include FDM, gas
and self-gravity and reach scale factor 0.0101. The run
used CPU build 1766278 at revision `51cf8e20). The 128³
replay used one OpenMP thread and the 256³ comparison
used four threads with one MPI rank in both cases.
The replay initial and final density grids reproduce
the previous 128³ HDF5 densities within the registered
absolute tolerance of 3e-12 in code density units.
The analysis confirmed the recorded time intervals.

The output event conservatively deposits gas and FDM
density on the same 128³ periodic analysis grid.
The four real64 density-only payloads occupy 134217728
bytes and preserve the component masses. The maximum
absolute total mass drift is 2.22e-16 in code units.
There are no full snapshots or backups.

The force differences below use the final RMS force of
the new uniform 256³ reference in the indicated region
as the normalization. The AMR mesh masks define all
regions, including for the two uniform runs.

| Comparison | Fine interior, final | Fine interface, final | Fine interface, force change |
| --- | ---: | ---: | ---: |
| Uniform 128³ versus uniform 256³ | 0.287% | 0.213% | 0.00255% |
| Native AMR base 128³ versus uniform 256³ | 7.642% | 8.658% | 8.642% |
| Composite AMR base 128³ versus uniform 256³ | 4.396% | 5.134% | 5.117% |
| Composite AMR base 128³ versus uniform 128³ | 4.367% | 5.116% | 5.117% |

The change column subtracts each run's initial force before
calculating the difference. Uniform grid refinement changes
the evolved force by only 0.00255% of the final reference
norm at the fine interface. The residual of the composite
AMR evolution remains about 5.12% there when using either
uniform reference. Thus the finite resolution of the
uniform 128³ reference does not explain the discrepancy
in the tested AMR history. With Fourier radii up to eight
the composite force-change difference from uniform 256³
is still 3.38% at the same interface. The comparison
measures the fixed periodic problem and does not establish
continuum accuracy in a galaxy.

The Slurm job exited successfully and input and artifact
checksums passed.
[Measured force differences and mass checks](resolution.json).
