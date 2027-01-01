# A CDM restart with stellar births and black hole feedback

The G451 pipeline uses separate binaries for the initial conditions
and subsequent restarts. We linked the [Philox stellar routine](../g451_stellar_draws_1919376/)
into each one. We used the small CDM and gas fixture from job 1792182,
which starts with one black hole, 960 dark matter particles and a
stellar efficiency of 0.30. Eight ranks advanced the gas through four
coarse steps. The first two scheduled outputs occurred at expansion
factors 0.02455482946 and 0.02793562028. This test lets us compare the
same simulation before and after a restart. It has different inputs
and clocks from the [QUMOND test](../g451_stellar_evolution_1919398/).

## Which reader restores the dark matter count?

Job 1919412 completed the two integrations but failed the particle
count check. The initial reader from build 1911552 had been used for
both. On restart the text header listed zero dark matter particles and
3,069 cloud particles. The [HDF5 species](rejected_reader.json) still
gave 960 dark matter particles and 2,109 cloud particles. The initial
reader is unsuitable for this restart.

Job 1919421 reused both continuous outputs. It read the first one with
the [G451 restart build](../../tools/g451_rank_epoch.py) from 1897471
and evolved only the last two steps. The log reported 960 restored
dark matter particles. The [comparison](result.json) verifies the
text headers against the HDF5 species at both outputs and checks the
earlier failure separately. This corrects the choice of reader in
the experiment. The production configuration already selected that
reader for restarts.

## Matched stellar particles

The first output contained 83 stellar particles. Both trajectories
then produced 9 and 43 more in successive steps. All 52 agreed in
step, level, identifier and birth mass. The final 135 stars, dark
matter particles, 18 gas fields, gravitational potential and forces
agreed in all measured quantities. The largest scaled difference
among the black hole and cloud fields was 1.10e-14. The continuous
calculation made 212 stellar updates and checked 2,332 element
transfers. The final black hole mass was 1.9051 million solar masses
in each trajectory.

The experiment tests restart consistency over two steps at fixed
rank count. The cosmological runs still use their existing sampler.
We must verify the absence of earlier births in both histories before
considering a common switch. Any comparison of two samplers after
star formation has begun needs a separate pair of runs from before
the first birth.

The [first three test outputs](previous.sha256) and [one new output](snapshots.sha256)
have separate manifests. Use `sha256sum -c local.sha256` here to
check the saved records. The input and log manifests refer to the
original directories on Grammar.
