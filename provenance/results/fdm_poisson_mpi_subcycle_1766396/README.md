# Periodic FDM Poisson background across MPI subcycles

Grammar job 1766396 reran the two-rank fixture from job 1765986
with CPU build 1766355 and the corrected assembled-source mean.
The fixed L6–L7 patch crosses the Hilbert ownership boundary.
The base level evolves the Hamilton–Jacobi–Madelung fluid and the
fine patch evolves the wave. The four accepted parent intervals
contain eight wave substeps. A fifth initial-source evaluation was
recorded at the terminal check. The run completed in 15 s with
exit 0 and created no snapshots or backups.

| Measured quantity | Result |
| --- | ---: |
| Base Poisson means over the run | 1.0000000009443737 to 1.000000000944381 |
| Fine Poisson solves in the four completed parent intervals using the same base mean | 8 of 8 |
| Mismatches between accepted gas and FDM intervals | 0 |
| Wave half-drifts with nonzero remote mass exchange | 16 of 16 |
| Remote parent faces per half-drift | 1,536 |
| Absolute difference between child intervals / parent interval | 0.00752–0.00753% |
| Maximum absolute half-drift closure error / unsigned face exchange | 1.89e-11 |
| Maximum absolute parent closure error / unsigned face exchange | 7.10e-12 |

The early-stop fixture uses the registered smooth initial modes and
unequal phase-limited child intervals. The reduction measures the full
base density after communication. Every fine solve reuses the recorded
base mean exactly at the logged precision. The remote mass credits
still close the measured fine mass change. The input and output
checksum checks passed. The comparison establishes MPI background
consistency and transport bookkeeping for a fixed patch on two ranks.
Spatial force accuracy for the HJM–wave path remains to be measured.
The synchronous composite path was validated separately at one rank.

Astra recommends a matched force-convergence study of the existing
distributed HJM–wave path before developing a distributed composite
operator. The study would compare base 64 and 128 cubed on two ranks
with the uniform 256 cubed reference, plus a one-rank repeat at base
64 cubed with the same patch and time sequence. Smooth resolved phase
and a specified coarse quantum-pressure treatment are required for
interpretation. The force comparison should separate the initial
mismatch from the force change and examine outliers near the MPI
boundary. Astra proposed a provisional screening target below 1 per
cent for the fine-interface force-change error at base 128 cubed.
A galaxy comparison also requires a separate force error budget and
validation of the wave representation in the disc.
