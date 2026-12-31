# G451 GRAFIC replay with eight OpenMP threads

Grammar job 1911719 replayed the two L12 decks of job 1801685 with the same lagMUSIC executable. The generation steps took 298.87 s for ΛCDM and 147.98 s for QUMOND, compared with 1,862 and 876 s in the one-core job. The eight-core ΛCDM peak RSS was 35.64 GiB, up from 30.99 GiB. Both orders of execution completed the initial-condition generation.

The comparison covered 90 GRAFIC arrays and five levels of shared white noise. The largest white-noise relative L2 difference was \(6.11\times 10^{-16}\). Refinement masks agreed and the density differences reached \(2.28\times 10^{-12}\) in ΛCDM and \(1.19\times 10^{-11}\) in QUMOND. The largest ΛCDM displacement difference was \(4.16\times 10^{-4}\), and the largest QUMOND gas velocity difference was \(2.62\times 10^{-5}\). Both values are relative L2 differences. No gas density crossed zero.

The first ΛCDM Poisson solution used four V-cycles with one thread and three with eight threads. The other solved residuals also changed. The replay fails the roundoff equivalence check for displacements and velocities. This motivates a replay with the original serial multigrid solve and threaded density FFTs. The queued L13 generation uses the validated one-core executable.

The [comparison](equivalence.json) and [accounting](slurm.psv) summarize the measured result. The run provenance and the exact replay code are in /gpfs/kjhan/RAR_QUMOND/analysis/g451_music_threads_1911719. Its source candidate was 09f32c66645f064e0a5e1f826b4529c101953119.

Grammar job 1911871 verified the saved hashes and removed the 95
temporary arrays and noise caches from the eight-thread replay, a
total of 20,371,306,476 bytes. The original initial conditions and the
archived comparison provide the reference for further checks. The
[cleanup inventory](removed_bytes.txt) lists the test files.

The follow-up replay 1911887 uses eight OpenMP threads for density
and transfer work and one thread for each multigrid Poisson solve.
The relink check with GCC 13.2 reproduced the archived executable
before compiling the solver wrapper. The replay compares the
complete L12 fields with job 1801685.
