# G451 gas kinematics before the first stars

The first pair of outputs was complete on 24 December 2026 at 01:59 KST.
We compared the same expansion factor in the two simulations at each of
three epochs. The ΛCDM model includes dark matter. The QUMOND run uses
the baryonic background with a cosmological constant. Equal redshifts
correspond to different elapsed proper times.

| Output | Redshift | ΛCDM job and step | QUMOND job and step | Stellar births in each box | Gas measurements |
| --- | ---: | --- | --- | ---: | --- |
| 00001 | 84.471 | 1801900, 175 | 1801899, 160 | 0 | [First pair](epoch-report.json) |
| 00002 | 71.082 | 1802556, 365 | 1802555, 320 | 0 | [Second pair](resume-report.json) |
| 00003 | 58.832 | 1804770, 572 | 1804769, 480 | 0 | [Third pair](extend-report.json) |

The inventories count all active stellar particles and all births since
initialization. Both counts are zero at every output. The peak hydrogen
number density in the tagged gas at the third output is 0.0793 cm⁻³ in
ΛCDM and 0.0412 cm⁻³ in QUMOND. The input value of `n_star` is 1 cm⁻³.

## Gas motions

We followed the [first measurement](../g451_gas_report_1808196/) at each
epoch. Each model has its own centre at the peak hydrogen density in gas
with a tracer fraction above one half. Gas within 2 proper kpc defines
the bulk velocity and spin axis. Each ring samples 64 azimuths weighted
by gas density. The table gives the signed mean azimuthal velocity and
the rms radial velocity, both in km/s, for the latest pair.

| Proper radius (kpc) | ΛCDM mean vφ | ΛCDM rms vR | QUMOND mean vφ | QUMOND rms vR |
| ---: | ---: | ---: | ---: | ---: |
| 0.25 | −0.04650 | 1.238 | −0.000223 | 0.00810 |
| 0.50 | 0.00244 | 2.175 | 0.000050 | 0.01410 |
| 1 | 0.03360 | 3.758 | −0.000083 | 0.02771 |
| 2 | 0.09467 | 6.796 | −0.000288 | 0.05698 |
| 4 | −0.11077 | 10.295 | 0.001198 | 0.11468 |
| 8 | 0.02210 | 10.804 | 0.001468 | 0.23143 |

The direction of the mean azimuthal motion varies with radius. Its
magnitude is smaller than both the azimuthal dispersion and the rms
radial speed at all six radii in both models at all three epochs. We cannot
assign a disc radius. Gas outside the sample and structure below the
resolution of the central rings remain unconstrained. The independently
selected peaks do not yet establish the identity of a bound galaxy
across simulations. These gas velocities cannot yet supply a galaxy
rotation curve for a test of the RAR.

## Time remaining from output 00003

Grammar jobs 1807256 and 1808197 measured the first pair. Job 1858863
used the same readers on the next two pairs. Its [clock file](extend-forecast.json)
extrapolates a constant rate per unit of supercomoving time. Over the last
4 and 12 complete intervals, the QUMOND estimates are 16.3–16.7 h to
z = 49 and 34.7–35.5 h to z = 39. For ΛCDM they are 11.7–12.0 h and
24.8–25.5 h, respectively.

For planning, we also allow for the declining ΛCDM timestep. In the last
207 updates, the expansion factor increased from 0.01387312 to 0.01671341.
The mean change in ln(a) was 0.0008998 per update, consistent with
`aexp_step_limit=0.0009`. That rate gives about 200 updates to the
expected [step 621 epoch](../g451_step621_1804829/) and a further 248
to a = 0.025. QUMOND needs 141 updates to step 621 and roughly 158
more to [z = 39](../g451_z39_1804886/) at its current step limit.
The actual QUMOND output determines the matching ΛCDM expansion factor
near z = 49. Only the z = 39 pair has a fixed target expansion factor.

| Model | Mean seconds per step over 4 / 12 intervals | Run hours to z ≈ 49 | Cumulative run hours to z = 39 |
| --- | ---: | ---: | ---: |
| ΛCDM | 221.4 / 219.3 | 12.2–12.3 | 27.3–27.6 |
| QUMOND | 417.4 / 428.0 | 16.3–16.8 | 34.7–35.5 |

The queue requires 1804835 to finish before 1804836 starts. Together
they take about 29 h at these rates. Jobs 1804893 and 1804895 can then
run concurrently. In that case both outputs at z = 39 take about 47–48 h
from the start of 1804835. If the jobs run serially, the total is about
62–63 h. These windows indicate sensitivity to recent timings. The
previous QUMOND segment averaged 342 s per update including job overhead,
so a change in runtime conditions can shift the estimate by several hours.
Queue delays, smaller adaptive steps and future changes in the mesh carry
additional uncertainty.

The two input manifests prefixed with `epoch-` refer to the original
Grammar analysis directories `g451_gas_report_1808197` and
`g451_pair_eta_1807256` under `/gpfs/kjhan/RAR_QUMOND/analysis/`.
The other manifests refer to `g451_followup_rings_1858863` in that
directory. They include the scripts used on the computing node. The
compact copies here contain the measured tables and the revision of
the [analysis job](../../tools/g451_followup_rings.sbatch).
