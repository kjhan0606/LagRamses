# Which stars define the G451 rotation curve?

The [production prescriptions](../g451_birth_mass_1923324/) set different
minimum gas masses for a stellar event. In the L13 zoom, some of the
stars used to centre and orient the galaxy may have formed in cells with
too little gas to supply one L12 event. These stars can influence the
measured gas velocities even if the velocity field stays fixed.

For each model the [analysis](../../tools/g451_birth_frame.py) uses the
association selected in the completed L13 pair. It reproduces its membership
with the original 1 kpc linking length, follows birth records through the
restart sequence and checks the particle IDs, initial masses and proper
birth times against the final output. A cell qualifies for omission when
half its gas mass just before birth falls strictly below one L12 event.
An output with no stellar frame has no curve to test.

The code measures the omitted fractions of both birth mass and present
stellar mass. It uses present masses to recompute the periodic centroid,
bulk velocity and spin of the remaining members without linking them again.
If the group empties or loses its axis, the result records that loss.
Otherwise the code samples the same gas field at 64 azimuths at the
original proper radii in the new plane. The archived curve supplies the
reference. A change in sign can indicate a reversal of the adopted axis.
Inspect the angle and the resolved intervals alongside the signed velocities
and the change in squared speed divided by radius.

The experiment measures sensitivity to the choice of frame. It does
not predict how the coarser simulation would evolve or supply a new
baryonic acceleration. The independent L12 and L13 runs test those
changes. No production stellar frame was available at registration.

## Running the comparison

After a verified L13 pair selects a stellar association, check the
[Grammar script](../../tools/g451_birth_frame.sbatch) and the queue.
Submit once per selected model from the repository root with
`sbatch provenance/tools/g451_birth_frame.sbatch "$revision" "$epoch" "$pair_job" "$model"`.
Use the full source revision, an epoch such as `z4`, the L13 pair job ID
and `l` or `q`. The script reads the existing snapshot, writes a compact
JSON report and starts no evolution. The [scheduler check](preflight.json)
used test mode only.

The [tests](tests.txt) use synthetic data. They cover the transition at
the exact mass limit, a changed rank log, periodic boundaries, a reversed
spin and loss of the axis. For both gravity branches they also check
native gas sampling when the plane stays fixed and when the centre moves.
