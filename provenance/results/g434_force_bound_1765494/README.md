# Group 434 comparison against matched Newtonian baryon-only gravity

Grammar job 1765311 evolved the same baryonic initial condition with
Newtonian gravity to a = 0.01046884562391525 (z = 94.5215). The control
saved no new snapshot. The QUMOND reference uses the same 24 coarse
steps and native leaf count. Grammar jobs 1765493 and 1765494 combined
volume-weighted force norms with the matched .085-versus-.17 QUMOND
timestep comparison.

The reverse triangle inequality bounds the force change from below
in each region using the full-box Newtonian force norm. Outside the
initial zoom mask, the ratio of the measured QUMOND timestep change
to the QUMOND–Newtonian force difference is at most 4.404e-6.
The bound applies to a volume-weighted L2 norm and covers neither
individual cells nor error relative to a vanishing timestep. Inside
the initial zoom mask the full-box Newtonian norm exceeds the
regional QUMOND norm, so this method supplies no positive lower bound.
Grammar job 1765503 is the checkpoint-producing Newtonian control
for the direct regional calculation in job 1765504. This is an
early gas and force comparison. The matched Lambda CDM run includes
dark matter and answers a different question.
