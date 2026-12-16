# Temporal force differences on the fixed HJM–wave patch

Grammar 1765993 used the initial and final states of the
subcycled run from Grammar 1765919 as the baseline.
The two new runs reused the same binary and ICs on the same
L6–L7 patch, with HJM on L6 and two wave steps on L7 per parent
step. They halved and quartered the expansion timestep cap
and matched the endpoint at scale factor 0.0101. The gas and
FDM clocks agreed for each history. Slurm reported exit 0 and
the original input and artifact manifests passed verification.

| History | Parent steps | Wave steps | Maximum parent interval, code units | Maximum wave interval, code units |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 4 | 8 | 0.0555623 | 0.0277811 |
| Half cap | 7 | 14 | 0.0277811 | 0.0138906 |
| Quarter cap | 13 | 26 | 0.0138906 | 0.00694529 |

The same periodic Poisson reconstruction uses the gas and FDM
densities on a 128³ grid for all three histories. The denominator
in the first two columns below is the RMS force change in the
quarter-cap history, evaluated in each region. The last column
uses the final force of the quarter-cap history for normalization.

| Region | Baseline to half cap | Half to quarter cap | Half to quarter cap, relative to final force |
| --- | ---: | ---: | ---: |
| Fine interior | 0.0949% | 0.0358% | 0.00152% |
| Fine interface | 0.599% | 0.303% | 0.0143% |
| Coarse interface | 1.71% | 0.857% | 0.0168% |
| Coarse exterior | 0.0483% | 0.0243% | 0.000475% |

Both boundary differences in the full field decreased by
about a factor of two when the maximum accepted timestep
halved. With integer Fourier radii up to eight, the half-to-quarter
differences were 0.227% on the fine side and 0.264% on the coarse
side, relative to the retained force change. The maximum relative
drift in total gas or FDM mass was 7.78e-16. The net wave mass
gained by the refined patch changed by 4.27% from the half to
the quarter cap relative to the latter increment. The contraction
measures sensitivity to time discretization on this patch. The
finest result still has finite timestep and grid errors.

The two new HDF5 files total 135142304 bytes. The run wrote no
backups and reused the baseline initial dump.
[Diagnostics](convergence.json) include each force norm and the
two Fourier cuts. The [output policy](output_policy.txt) identifies
the new effective inputs.
