# The initial G451 gas in the rotation measurements

Each ring samples the native AMR velocities at 64 azimuths.
We use the density of the passive G451 tracer to weight gas from
the initial G451 region. We use the remaining density as the
untagged weight. Each cell supplies the same velocity
to both measurements. The sum of the weighted component velocities
recovers the mean velocity of all the sampled gas. The stellar-frame
RAR analysis reports these contributions at the radii it measures.

Grammar job 1916324 repeated the six available gas-peak frames in
the verified L12 pair at redshift 48.982113. Around the maximum of
tagged hydrogen density, the resolved ΛCDM rings at 0.5–8 proper
kpc had a G451 contribution of approximately 100 per cent. The
resolved QUMOND rings at 1–8 proper kpc spanned 56.0 to 39.7 per
cent. In the QUMOND frame centred on the fixed intersection peak,
the resolved rings were approximately 100 per cent tagged.
The tracer contribution varies across centres and radii.
[Radial measurements](ring_tracer.json) and
[original gas-peak frames](../g451_pair_update_1890162/README.md).

At 8 proper kpc in the QUMOND tagged-density frame, the mean
azimuthal speed is +0.00066 km/s for all the gas and −0.0605 km/s
with the tracer weight. In all the resolved rings of the two
tagged-density frames, the ratio of the magnitude of the tagged
azimuthal mean to the larger of the radial rms speed and azimuthal
dispersion is at most 0.188. Both models have zero stars in this
pair. These measurements show how the target selection affects
velocity measurements in the gas before disc formation.

The job verified the two native checkpoint manifests and reproduced
the archived total-gas kinematics in every ring. It completed in
20 seconds and reached about 123 MiB peak resident memory.
[Accounting](slurm.psv), [inputs](snapshots.txt), and
[regression tests](tests.txt).
