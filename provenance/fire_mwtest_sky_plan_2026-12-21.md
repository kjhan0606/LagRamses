# Can projected gas rotation reveal the outer difference?

The [fixed-field comparison](fire_mwtest_projection_2026-12-21.md)
gave a negative outer mean in all three galaxies, but switching to gas
motion reversed the sign for m12f. We know that outcome. This exercise
tests how much more we lose when we project the gas. These are simulated
ΛCDM galaxies. Neither the simulated gas nor the synthetic circular
orbits represent a self-consistent QUMOND gas simulation.

## Frozen choices

Use the original 512³ accelerations, without adjusting stellar masses.
Project the gas inside 20 kpc from each of m12i, m12f and m12m at
inclinations 45°, 60° and 75°, with eight azimuths separated by 45°.
Weight each particle by its mass times its neutral hydrogen fraction.
Deposit the brightness and its velocity moment in 100 pc pixels.
Keep the same positions and weights for original velocities and for
two sets of circular velocities assigned at the true cylindrical radius.
Use the original simulated circular speed or the QUMOND circular speed
for the injections. Interpolate linearly in velocity, start at zero and
hold the last value fixed beyond 17.75 kpc.

Convolve both moments with a circular Gaussian of FWHM 0.5, 1 and
2 kpc. Assume a known centre, systemic velocity and a known unblurred
brightness map. Compute predictions for a thin disc from each pixel
centre, then convolve. Compare known geometry with a single geometry
inferred from the beam-corrected second moments of brightness in a
15 kpc sky aperture. Use no kinematic estimate of inclination. Reject
unphysical moments and inclinations outside 20°–80°.

Measure the coefficient of sin(i) cos(θ) by brightness-weighted least
squares in 0.5 kpc rings from 7 to 14 kpc. Require positive speeds,
positive denominators, at least 1% of the radial window's flux in
each ring and at least 20% of that ring's light on each side. Use
all six fit rings and eight outer rings or record a failure. For each
target and prediction calculate twice the mean log speed ratio in
the outer rings minus twice the mean log speed ratio in the fit rings.
A constant velocity scale cancels exactly.

## Decision and scope

Measure the signed contrast relative to QUMOND. For each circular
injection and the original gas, record which prediction has smaller
absolute contrast after normalization. A difference below 0.0001 dex
counts as a tie. This numerical convention does not measure statistical
significance. The main case is 60°, FWHM 1 kpc with angles inferred
from the light. Report all eight views and both injection directions
separately. Count ties and failures. Test exact geometry and the
other inclinations and beams as sensitivity checks. Views are correlated.
A successful noiseless test cannot establish survey sensitivity.
A reversal for real simulated gas despite successful circular injections
would implicate the kinematics under the adopted geometry and weighting.

The test has no channel masks, thermal selection, line noise, radiative
transfer or reconstructed mass map. No observed velocities enter it.
