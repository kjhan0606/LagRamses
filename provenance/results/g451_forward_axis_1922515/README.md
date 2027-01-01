# When to continue the original G451 zoom pair

The original L12 sequence can reach a stellar candidate before the
[common L12 and L13 calculation](../g451_axis_1922388/). Two particles
in orbit define a direction even when neither galaxy has a resolved stellar
disc. The original controller could stop if a pair defined the stellar frame,
two adjacent gas rings showed rotation in both models and the lower bound
on the ΛCDM particle count reached one million.

At z = 19, 14, 9 and 7, the [controller](../../tools/g451_forward.py)
now checks the omission measurements for the same stellar associations
that defined the rotation curves. If deleting any member erases the spin
axis in either model, the calculation can advance to the next planned
redshift. This uses the [same test](../../tools/g451_l13_history.py) as
the joint analysis. The measured rings and the count within R200c remain
available. The check does not establish that the axis is precise. A large
finite tilt on its own does not trigger another integration.

## Software checks

We ran the old and new controllers on the same checksummed synthetic
reports at all four redshifts. All examples had a common interval of
1–2 proper kpc and a lower bound of one million finest CDM particles.
The [twelve decisions](decisions.json) illustrate the effect.

| Stellar samples | Original | Updated |
| --- | --- | --- |
| Nine members in each model, all reduced axes defined | Compare | Compare |
| Two members in QUMOND, neither reduced axis defined | Compare | Continue |
| Nine members in ΛCDM, one reduced axis undefined | Compare | Continue |

The [isolated restart test](staged.json) checked 33 staged files against
Git, reused the submitted QUMOND job in a mock scheduler and exercised
registration through z = 4. The [regression suite](tests.txt), [epoch
tests](epoch.txt) and [joint analysis rehearsal](joint.txt) overlap.
These tests do not provide simulated galaxy measurements.

To reproduce the comparison from the repository root, use the project Python
environment and the source at cb264915af2937873ea8c55a700038c8a195e8d7.

```bash
tmp=$(mktemp -d)
git show cc85933071a494c51e5e5c24b0f0952e4f98c754:provenance/tools/g451_forward.py >"$tmp/previous_forward.py"
d=provenance/results/g451_forward_axis_1922515
PYTHONPATH="$tmp:$PWD/provenance/tools:$PWD/tests" python -sB "$d/compare.py" | cmp - "$d/decisions.json"
```

## Registration on Grammar

The [previous sequence](original.jsonl) pointed to cc8593307. The
[replacement](jobs.jsonl) also enables the [two rotation curve
comparisons](../g451_epoch_contrasts_1910200/) at subsequent outputs.
It uses the same running ΛCDM writer 1913267, verified QUMOND output
1910324 and scheduled QUMOND continuation 1913546.

| Purpose | Previous | New |
| --- | ---: | ---: |
| Paired z = 39 measurement and continuation | 1922309 | 1922515 |
| Elapsed proper time | 1922310 | 1922517 |
| Registration of z = 29 rotation analysis | 1922311 | 1922519 |
| Circulation | 1922312 | 1922521 |
| Shear | 1922313 | 1922523 |
| Shear figure | 1922314 | 1922525 |

We checked the [resource requests](resources.json), the submitted scripts
and the [dependencies](switch.psv) before cancelling the previous jobs.
[Accounting](accounting.psv) shows zero elapsed seconds for all six
cancellations. The [new queue](after.psv) contains a single sequence.
The [test-only results](preflight.jsonl) are scheduling tests. No
additional integration or output was requested in this replacement.
Registration records reside in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_forward_axis_0EmJpQ0t`.
