# Polynomial smoothing on a fixed spherical source

Grammar job 1776391 replayed the 85,520-leaf L24 Gaussian from 1775251.
The isolated build changed the correction after the FFT interpolation.
A degree m polynomial applies m leaf operators per correction. Each step
uses the fourth-kind Chebyshev recurrence normalized to unity at zero
on the assumed spectral interval [0,2]. The AMR operator may be
nonsymmetric. This interval is a trial choice with no spectral guarantee.
Both field solves check the original unpreconditioned residual at 1e-9.

| GMRES restart | Degree | Newtonian iterations | QUMOND iterations | Seconds |
|---:|---:|---:|---:|---:|
| 200 | 1 | 158 | 199 | 9.009 |
| 40 | 1 | 1200, failed | skipped | 15.097 |
| 40 | 4 | 77 | 160 | 6.258 |
| 40 | 8 | 26 | 31 | 2.815 |
| 40 | 16 | 15 | 17 | 2.890 |

Degree one gives the original damped Jacobi update in exact arithmetic.
The failed solve reproduces the restart sensitivity. All converged runs
give the same relative RMS errors against the spherical reference to
within 1e-5 relative tolerance (0.7565% Newtonian and 0.5355% QUMOND).
Elapsed times include srun startup, one trial per combination. Degree
eight is a candidate for distributed testing. The difference from degree
sixteen is too small to rank them reliably. The test does not establish
a speedup for MPI, evolving gas or the L14 zoom.

The compiled sources can be regenerated from job.sbatch and revision.txt.
The production solver and its defaults did not change.
