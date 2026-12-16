# Spatial resolution of the force change in subcycled HJM–wave AMR

Grammar job 1766018 evolved the L5–L6 and L7–L8 meshes and
reused the L6–L7 history with the shortest intervals from
Grammar 1765993. All three cases used one MPI rank, the same
CPU executable, the same physical refinement mask and the
same signed input modes sampled at their native resolutions.
The gas and FDM clocks agreed in all three cases. Each
integration used the same 13 parent intervals and reached
scale factor 0.0101. The two newly evolved cases each produced
an initial and a final snapshot. The four HDF5 files total
1096786768 bytes. No backups were written.

The analysis deposits leaf mass on the same periodic 128³ mesh
and applies one Poisson reconstruction to each state. The force
change is the difference between each history's final and initial
reconstructed force. The reported percentages divide the RMS
difference between force changes by the RMS change of the
base-128 history in the corresponding region and Fourier band.

| Region | Base 32→64, full | Base 64→128, full | Base 32→64, modes ≤8 | Base 64→128, modes ≤8 |
| --- | ---: | ---: | ---: | ---: |
| Fine interior | 16.70% | 15.73% | 15.39% | 10.68% |
| Fine interface | 32.77% | 12.19% | 16.74% | 10.32% |
| Coarse interface | 26.90% | 21.67% | 11.43% | 10.33% |
| Coarse exterior | 7.05% | 1.89% | 6.23% | 2.13% |

Every regional difference decreases between adjacent pairs.
The remaining long-wavelength differences at the interface
are about ten per cent of the force change on the finest
grid. The fine-interior and coarse-interface full differences
decrease slowly. This contraction does not establish an
asymptotic order or adequate force-change accuracy for the
RAR analysis. The matched fixed-mesh timestep check measured
0.303 and 0.857 per cent on the fine and coarse interface
sides under its own reference normalization. The spatial
discrepancies here exceed those time-step discrepancies.

The maximum global relative drift of either mass component
is 7.78e-16. The net wave mass gain inside the refinement
patch decreases from 1.590e-7 to 1.536e-7 to 1.476e-7 in
code units across the three resolutions. Mass conservation
and clock agreement do not bound local force error.

Slurm reported exit 0. Input and artifact checksums passed in
the run directory. [Numerical results](convergence.json)
include absolute differences in code force units and the
actual parent steps. [The output policy](output_policy.txt)
lists both new effective inputs.
