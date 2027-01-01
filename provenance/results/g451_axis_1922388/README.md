# G451 stellar angular momentum and the first common RAR interval

A pair of star particles can have a co-rotating kinetic energy fraction
of one. This measures the orbital motion of the pair. It provides no
independent test of a stellar disc. Removing either particle leaves the
other at rest at its own mass centroid, so the remaining angular momentum
is exactly zero. The direction is undefined.

The [replay](replay.py) sets two particles at x = ±0.1 proper kpc
with y velocities of ±5 km/s and subtracts the mass centroid. It uses
the same synthetic gas comparison in both cases and supplies a synthetic
planner receipt. The test makes no Slurm calls. The [previous code](before.json)
reported a 180° reversal after one omission at a mass ratio of one million
to one. Roundoff left a nonzero vector after subtraction. The
[updated code](after.json) reports two undefined directions for each pair.
For both mass ratios, the full spin points along +z, the energy fraction
remains one and the same projected interval qualifies.

## When to continue

For each model at L12 and L13, we remove each member in turn and recalculate
the direction about the new mass centroid and bulk velocity. The first
comparison still records the common interval and can proceed to the SPARC
comparison. If any deletion leaves the direction undefined, the observer
flags that model and resolution and requests the next planned epoch.
The restart check verifies the counts, the flagged frames and the number
of projected intervals free of enclosed coarse CDM. The existing z=39 plan
covers a request at z=49. The sequence ends at z=0.

The synthetic example changes the decision at z=3 from stopping to requesting
z=2. These redshifts belong to the test. The criterion does not establish
rotational support or numerical convergence. A large finite tilt remains
in the record without triggering a restart on its own. Earlier two-particle
measurements receive the exact omission counts in the joint report.
A legacy report with no such test cannot authorize extra evolution.

## Reproduction and registration

From the repository root, run the following with the project Python environment.

```bash
replay="$PWD/provenance/results/g451_axis_1922388/replay.py"
for rev in f0f983126c970b179395bc7c5d4d8159d10d5877 b6e350fcab35c5492c8a1d9497390bc6d8af1878
do
    work=$(mktemp -d)
    git archive "$rev:provenance/tools" -- '*.py' | tar -x -C "$work"
    (cd "$work" && python -sB - < "$replay")
done
```

The [analysis suite](suite.txt) and [particle reader tests](reader.txt)
passed 171 distinct checks. The [staging test](staged.txt) also ran
55 checks using the files selected by the batch scripts.

On 2027-01-02 KST Grammar registered [analysis job 1922388](binding.json)
after job 1921447. The [preflight](preflight.json) tested the request
only. Its simulated start time is not a queue forecast. We verified the
script and resource requests before cancelling [1922169](accounting.psv)
at zero elapsed time. The [initial](before.psv) and [final](after.psv)
queues agree on the ten other jobs and their dependencies. The working
directory is `/gpfs/kjhan/RAR_QUMOND/analysis/g451_axis_1Dz6DTE6`.
No hydro job or snapshot was added during the replacement.
