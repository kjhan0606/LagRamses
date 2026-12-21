# Separate the choice of perturbation from the size of the response

The first [transfer](fire_gas_transfer_plan_2026-12-21.md) gave a smaller
response in each of the other seven galaxies. This follow-up uses those
same galaxies after seeing their results. It is a diagnostic of selection
on m11b. No new host is tested.

On the fine grid and the original 8.25 and 10.25 kpc rings, apply the
same linear optimization separately to each galaxy. Keep the original
ten annuli and the bound of 20% on each mass change. Conserve the total
gas mass and both Newtonian baryonic accelerations. Compare the predicted
linear change in log acceleration ratio along the transferred direction
with the largest permitted linear response. Evaluate both signs of
each new direction with the nonlinear field solver. Verify the
directional derivative with a centred difference, and check the
original baryon and QUMOND fields.

Also compute a direction-independent diagnostic. Draw a uniform
direction in the seven-dimensional null space of the three constraints,
at radius 0.2 in the Euclidean norm of fractional mass changes.
The exact first-order rms of the one-sided response is 0.2 times
the projected gradient norm divided by √7. This smaller sphere lies
inside the box, without weighting the directions by gas mass.
It defines a common mathematical scale. It is not a probability law for
real gas variations. Compare the forced response and the host-specific
sensitivity without choosing new radii.
