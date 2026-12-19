# Gas density response to a change in initial velocity

Grammar 1789308 used revision d1882fba and the [five calibrated runs](../peak_velocity_fourway_1782520/).
It verified the IC hashes for all five inputs. Within each baryonic pair
only the gravity switch changes in the namelist. The velocity exchange
changes exactly 21 of 70 GRAFIC files. Both velocity choices use the
same baryonic density and thermal state. No QUMOND regrid marker or
monitored pre-cooling negative energy was detected. The five snapshots
cover every selected cell of the 128³ L14 cube at a = 0.01007596192292711.
The original three branches reproduce the initial, final and change
standard deviations in 1782601. The blocks belong to one realization.

Let B and L0 be the initial baryon-only and ΛCDM gas contrasts.
Q, N and L denote the final QUMOND, Newtonian baryon and ΛCDM fields.
Qs and Ns use the exchanged velocities. We average each field over
disjoint comoving blocks and subtract its spatial mean. Amplitudes
are Euclidean norms divided by the norm of the indicated reference.
The cosine of the centred fields is their Pearson correlation.

| Comoving kpc/h | Q/L amplitude | Qs/L amplitude | r(Qs,L) | r(Qs−B,L−L0) | r(Ns−B,L−L0) |
|---:|---:|---:|---:|---:|---:|
|24.41|0.00021910|0.024266|0.99805|0.57506|0.57499|
|48.83|0.00026289|0.024277|0.99948|0.78817|0.78814|
|97.66|0.00032955|0.024232|0.99979|0.91807|0.91806|

The exchanged velocity produces a similar spatial pattern to ΛCDM at
very low amplitude. Removing three linear gradients gives Qs/L between
0.02433 and 0.02439, with correlations above 0.9979. At 24.41 kpc/h
the norm of the difference between the two change fields is 1.130 times
the norm of L−L0. The change in Qs has amplitude 1.354 times that of L−L0.
A high correlation of the endpoint patterns alone would hide this mismatch.

We also tested Q−L = (B−L0) + [(N−B)−(L−L0)] + (Q−N).
The signed projection of B−L0 on Q−L, divided by the squared norm of
Q−L, is 0.9893–0.9904. This is a vector identity with correlated terms.
The projections are not variance fractions. The gravity response at
fixed original inputs has norm 5.46e-8 to 8.21e-8 times that of Q−L.
The exchange breaks the density–velocity relation. These short runs
cannot constrain a cosmological MOND transfer function or a galaxy RAR.

The [star and black hole criteria](../peak_star_eligibility_1782450/summary.json)
give peak hydrogen densities 0.188 and 0.291 per cubic centimetre
for Q and L. No tagged cell passed the stellar or joint sink gas criteria.
The snapshot diagnostics cannot validate feedback in an evolved galaxy.
