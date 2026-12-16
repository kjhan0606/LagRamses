# FDM subcycling on two MPI ranks and with unequal child steps

Grammar 1765968 built lagRamses at revision
`f848812e` with the CPU FFTW and MPI configuration. Runs 1765969
and 1765970 each advanced four HJM parent steps and eight wave
child steps on a fixed L6–L7 mesh. The gas and FDM clocks
agreed at both levels in both runs. Slurm reported exit 0 for
the build and each run. The input and output manifests passed
SHA-256 verification in the run directories. Neither run
created a simulation dump or a backup.

| Grammar job | Test | Maximum half-drift mass residual | Maximum parent-step mass residual |
| --- | --- | ---: | ---: |
| [1765969](1765969_clock.json) | Two ranks with inter-rank parent credits | 1.31e-9 | 1.15e-9 |
| [1765970](1765970_clock.json) | One rank with unequal wave steps | 1.51e-11 | 8.73e-12 |

The residuals measure the absolute mismatch between the fine
wave mass change and the applied parent credit divided by
the sum of absolute face transfers. Run 1765969 recorded 1536
faces with remote parent ownership on every one of its 16
half-drifts. The unsigned remote mass ranged from 8.67e-10 to
1.07e-8 in code units per half-drift.

In run 1765970 the two child intervals in the first parent
step were 0.0031853 and 0.0034316 in code time. The absolute
difference divided by the parent interval ranged from 0.71
to 3.72 per cent over the four steps. Each pair summed to the
corresponding accepted HJM parent interval.

The tests used different fixed patch and phase configurations
to exercise the two numerical paths. The results establish
clock and mass-balance closure for those configurations.
Force convergence in space and time and the joint MPI and
unequal-step case still need to be measured.

The archived checksum lists refer to the original run
directories. For each job the bundled clock JSON matches the
`clock.json` entry in its original checksum list. The output
policies identify the effective namelists and report the free
bytes measured at launch.
