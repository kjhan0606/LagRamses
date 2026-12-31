# G451 transport failure and recovery

Both QUMOND attempts finished 27 updates from the same
checkpoint and effective namelist. Both reached step 648 at
redshift 47.1968801275. The next hydrodynamic update produced
an internal energy of about \(-1.037\times10^{-13}\) in one
level-8 cell, in code units. The native QUMOND publication
check rejected the state. The first fatal diagnostic is on
MPI rank 3 in job 1907888 and MPI rank 14 in job 1910061.
Slurm recorded the first attempt as a cancellation in the MPI
step, while the rank log identifies an application abort.
Both attempts ended with only the linked input snapshot.

Grammar job 1910320 compared the complete log prefix through
step 648. The runs used distinct executables and different
MPI decompositions. At the recorded precision they give the
same expansion factors and leaf counts. Over the 82 recorded
gravity fields the RMS acceleration differs by at most
\(9.88\times10^{-15}\) in relative terms. The largest relative
Poisson residual is \(9.48\times10^{-10}\) to three significant
figures. The largest relative differences in gas mass and
integrated gas energy are \(4.00\times10^{-14}\) and
\(5.15\times10^{-14}\). The measured update cost, excluding
the first update, is 405.81 seconds on 16 ranks and 115.12
seconds on 64 ranks. Neither run contains a star or sink at
the last shared state. The comparison uses global
diagnostics and measures no local AMR force error.

Grammar job 1910318 verified the exact LLF recovery template
from the original checkpoint and exercised the subsequent
input checks with sample headers. The template changes the
Riemann solver from HLLC to LLF and enables minmod velocity
slopes limited by the sound speed. The pressure correction
remains disabled. The production test uses the same
64-rank writer, feedback, enrichment, cooling, Poisson
tolerance and initial checkpoint. Only the redshift 39
output is scheduled, at \(a=0.025\), with an estimated
10.87 GB of data and zero backups.

Production job 1910324 has the validated pinned revision
and must evolve beyond the failed interval with positive
internal energy. Both mass and kinematics jobs wait for
1910324 and the ongoing Lambda CDM job 1804895. Jobs 1910333
and 1910334 will measure the RAR and prepare the next
integration after the paired checks. The failed jobs and
their logs remain on storage. A separate convergence test
can measure sensitivity to hydrodynamic discretization.
