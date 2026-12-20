# Does the m11b gas perturbation transfer to seven other galaxies?

The [original test](fire_gas_response_2026-12-21.md) selected a gas
redistribution to maximize a linearized QUMOND response in m11b.
We have already seen the unperturbed forces and velocities in all
eight systems. Freeze the transfer before computing any perturbed
QUMOND field outside m11b. No observed rotation curves enter.

Use the original ring centres 8.25 and 10.25 kpc, separated by 2 kpc.
These were used in the [gas study](fire_m11b_crossing_2026-12-21.md).
Do not solve for new roots. A match between these two ring forces
is a different question from preserving each force across mass changes.
Only m11b supplied an [outer match](fire_host_pairs_2026-12-21.md).
Report both quantities. Include all eight galaxies, label m11b as
the pilot and separate Core from MHD+. Apply the archived ring cuts
for the projected interpretation, including the failure in m11i.

1. Keep the 20 kpc aperture, centre, gas axis, particle positions,
   stars and native dark matter of each host at snapshot 600. Use
   the ten [annuli and fractional mass changes](results/rar_m11b_response_1799322_0/annuli.csv)
   of the fine m11b run. On the 512³ grid in a 64 kpc box, project
   this ten-component vector orthogonally onto the null space of
   the host's gas mass and two Newtonian force constraints. If any
   magnitude exceeds 0.2, reduce the whole vector proportionally.
   Record the direction and overlap with the template before computing
   any QUMOND response. Never use the target halo or QUMOND to tune it.
2. With both signs and the original gas, solve for the full QUMOND
   field and the Newtonian field with the original dark halo. Check
   the original profiles at all 160 radii. Repeat with the same vector
   on the 256³ grid at 64 kpc and 384³ at 96 kpc. Keep 250 pc
   Gaussian mass smoothing. Define D = log10(g_outer/g_inner) and
   response S = D(plus) − D(minus). Test whether S is positive
   in QUMOND across meshes and report every reversal. Report the
   actual change for the Newtonian halo on each mesh. Its response
   vanishes on the fine mesh by construction.
3. Project the circular speeds of the fine grid with the original
   60° inclination, eight azimuths, 100 pc pixels and 1 and 2 kpc
   Gaussian beams. Use 0.5 kpc rings. Repeat with the original neutral
   weights and then change the weights with the source, leaving the
   neutral fraction fixed. Check the unperturbed mock velocities and
   gas regularity flags against the prior runs. Report S for each
   model and the difference in S, with the median over supported views
   per galaxy. Require the existing flux and side balance cuts for both
   rings at all three masses. Report the regular subset separately
   using the original velocities. Sign agreement means numerical
   agreement under these settings. It gives no noise significance.

The outcome tests a specified direction of static gas redistribution.
The imposed changes do not follow trajectories in the simulation.
Tracer weighting and finite resolution can affect even a fixed dark
halo. A test of the live response requires actual time evolution.
