# Vertical transport of radial momentum in G451

Grammar job 1917335 read the verified G451 checkpoints at
redshift 48.98211 in the [recorded gas frames](../g451_projected_rotation_1912382/native_view.json).
Both outputs precede stellar birth. The job completed in 40 seconds
on two CPUs. It saved compact ring measurements from the existing
snapshots.

We sample the velocity fields at 64 azimuths in the midplane and
in two planes placed symmetrically above and below it. The plane
offsets are 0.25 and 0.5 proper kpc. The vertical term in squared
speed units is \(-R\,\partial_z\langle\rho v_R v_z\rangle_\phi /
\langle\rho\rangle_\phi\). The velocities are relative to the
peculiar velocity of the selected centre. We report the flux term
when every azimuth samples three distinct AMR leaves and the
stencil avoids the centre cell. The reported spatial residual
also requires independent adjacent radial samples.

At the finer spacing, the ΛCDM gas has sufficient vertical
sampling at eight of the nine radii, from 0.25 to 16 proper kpc.
The QUMOND gas has sufficient sampling at three radii with the
0.5 proper kpc spacing and at zero radii with the 0.25 proper kpc
spacing. In ΛCDM, both spacings give a negative vertical term at
1, 2, and 4 proper kpc. Its magnitude is 10–14 per cent of the
density-weighted inward gravity term across those samples. The
QUMOND AMR coverage leaves the spacing dependence unresolved.

The stellar-frame analysis uses the same signed terms on the
native gas once a stellar association defines the measurement plane.
The spatial residual includes time dependence and flow sampling
errors. The archived gas measurements precede any stellar-frame
rotation curve. The [native ring data](vertical.json) give both
spacings, and [Slurm accounting](slurm.psv) records the run.
