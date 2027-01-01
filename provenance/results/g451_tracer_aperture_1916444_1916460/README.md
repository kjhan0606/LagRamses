# Gas provenance for the G451 stellar association

The paired analysis integrates the gas density and the advected G451
tracer over a cube of side 2 proper kpc around each stellar centroid.
Each native AMR leaf contributes in proportion to its exact overlap
volume, including across a periodic face. The most massive stellar
association with a tracer mass fraction above one half supplies the
rotation frame. The centre cell's tracer fraction is also recorded.

Grammar job 1916444 evaluated six gas-density frames in the verified
pair at redshift 48.9821. The two snapshots precede stellar birth.
At the QUMOND maximum of the tagged hydrogen density, the G451
fractions were 58.20 per cent in the centre cell, 62.48 per cent in
the 1 kpc cube, and 58.21 per cent in the 2 kpc cube. The 2 kpc
volume contained 1,391 native AMR leaves. The five other centres
had a tracer fraction of one in both apertures. The read-only
replay finished in 28 seconds. [Measurements](tracer_aperture.json)
and [accounting](replay-accounting.psv).

Fourteen regression tests passed. The tests cover periodic clipping,
different refinement levels, and a stellar centroid whose cell has
lost its original tracer. They check that the selection follows the
integrated gas fraction.

Grammar planner 1916460 waits for the first native L13 outputs
from jobs 1915476 and 1915477. The paired analysis later uses the
new criterion when it identifies stellar frames. The separate
resolution registrar 1916462 waits for 1916460 and the L12
planner 1915742. See the [job graph](jobs.psv) and
[registration checks](registrations.after).
