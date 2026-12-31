# G451 Lambda CDM LLF restart on 32 MPI ranks

Grammar 1913181 took two coarse steps from the verified redshift
48.98211 checkpoint. The native reader restored the eight-rank
checkpoint, rebuilt the Hilbert domains, and kept all 51,043,042
CDM particles. The test used the LLF flux and sound-speed slope
limiter of the accepted eight-rank trial 1910379. It produced
zero new snapshots and backups.

The second update took 71.19 seconds on 32 ranks and 225.85
seconds on eight ranks. The largest relative gas mass and
energy differences across the two updates were \(4.49\times10^{-14}\)
and \(3.39\times10^{-14}\). The comparison allows rank-local
particle-list revisit counts to vary. The peak task RSS was
6.65 GiB. See the [measured comparison](comparison.json) and
[accounting](slurm.psv).

The production variant uses one scheduled checkpoint at
\(a=0.025\) with a 17004660696-byte size estimate and zero backups.
It uses the reader and LLF settings checked by 1913181. The
requested memory is 10 GiB per rank. Scaling the 248-update
earlier interval by the measured rate gives roughly five
hours of integration before startup and output checks. The
production limit is ten hours. The [fixture test](forward_test.txt)
also exercises the next run to redshift 29 on the saved domains.
