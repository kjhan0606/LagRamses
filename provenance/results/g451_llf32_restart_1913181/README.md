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

## Deployed through redshift 39

Grammar job 1913267 uses revision
`b49c573631cb0b587767adef4fb3ddb9752ab550` for the 32-rank
ΛCDM integration. The [record](deployment.psv) verifies the stored
scripts and dependencies. Jobs 1913271 and 1913272 measure the
enclosed mass and gas kinematics after the ΛCDM output passes
validation. Job 1913273 checks the radial extent of gas rotation.
Controller 1913547 now waits for the mass and kinematic
measurements before planning the next common output. It replaced
pending controller 1913274 and incorporates the independently
verified [QUMOND advance](../g451_q29_advance_1913546/). The paired analyses use the
verified QUMOND checkpoint from job 1910324.

On 1 January the scheduler estimated 08:02 KST on 2 January for
the start of 1913267. The eight-rank ΛCDM job 1912925 and its
dependent analyses provide a held fallback. Both runs draw from
the same verified ΛCDM checkpoint near redshift 49.
