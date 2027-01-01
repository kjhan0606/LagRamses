# G451 rotation curves and the RAR in the original zoom

The [archived stellar census and ring measurements](../g451_rar_epoch_1910200/pair.json)
for step 621 give zero stars in both models. We checked the digest
of this file against the original manifest. In a software regression
test we supplied this table to `paired_views` with no snapshot handles.
The [projection](projected_rotation.json) and [comparisons](epoch_contrasts.json)
correctly returned no measurements. No HDF5 file was read in this test.

For later epochs we ask two separate questions. Do the rotation curves
have the same logarithmic slope over a common interval of proper radius?
At a fixed Newtonian acceleration from stars and gas, how much do the
accelerations inferred from rotation differ? The second comparison can
use different radii. It requires overlapping acceleration ranges on all
three source grids and interpolates only between adjacent accepted rings
within a single source window. Both questions concern a stellar frame.
A failed projection leaves the native slopes available and records
the failure separately.

The [72 tests](tests.txt) ran with only the modules staged by
[g451_rar_epoch.sbatch](../../tools/g451_rar_epoch.sbatch). The synthetic
profiles include disjoint radii with overlapping accelerations and the
converse. These tests provide no evidence for a difference between
galaxies. Particle counts, stellar spin stability and resolution tests
are separate requirements for interpretation.

The existing controller 1922309 uses revision cc8593307. It and its
descendants can supply the two input files without a new hydro run.
For a completed epoch under that revision, verify the two input hashes
in its artifacts.sha256 and run the following command from a separate
analysis directory on a Grammar compute node. Both input files must
come from the same verified epoch. A new submission with the updated
epoch script writes the comparison automatically.

```bash
set -eu
test ! -e epoch_contrasts.json
(
    cd "$epoch"
    test ! -e FAILED
    grep -q '^G451_RAR_EPOCH_VERIFIED ' COMPLETE
    for file in pair.json projected_rotation.json; do
        grep -Fxq "$(sha256sum "$file")" artifacts.sha256
    done
)
python -sB "$tools/g451_epoch_contrasts.py" "$epoch/pair.json" \
    "$epoch/projected_rotation.json" >epoch_contrasts.json
```
