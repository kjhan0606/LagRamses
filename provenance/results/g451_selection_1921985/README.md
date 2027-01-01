# How much can the G451 gas fraction change before we select another stellar centre?

Stellar feedback adds gas to the cells around young stars. In the
[small tests](../g451_return_mask_1921827/), the gas mass increased
without a corresponding increase in the mass marked by the G451 tracer.
The effect on a single cell does not tell us whether we would choose
a different centre for the rotation curve. The [catalogue](../../tools/g451_rar_epoch.py)
uses the tracer mass divided by the total gas mass in a cube of side
2 proper kpc around each stellar association with a defined spin.
The fraction must exceed 0.5. Stellar mass determines the order of
preference, with the lower first star ID breaking a tie.

## Measurement in the paired analysis

The [joint analysis](../../tools/g451_joint_rar.py) now writes
`stellar_selection` in `joint.json`. The [calculation](../../tools/g451_selection.py)
holds all stars, gas fields and apertures fixed. It repeats the selection
at the original cut and requires agreement with the saved catalogue.
For a selected association with fraction H, the cut must be less than H.
For each association that outranks it, the cut must be at least as large
as that competitor's fraction. The largest of these fractions gives the
lower bound L, or L = 0 if the selected association ranks first.
The exact interval is therefore [L, H) for cuts in [0, 1). If no association
passes, H = 1 and L is the largest fraction in the catalogue, or 0 for
an empty catalogue.

The common interval is the intersection for both cosmologies at L12
and L13. Check `all_four_selected` before interpreting this interval.
An empty selection can also be stable. At either boundary the report
gives the replacement association, if any, and the shortest periodic
distance between the two centres in proper kpc. These distances do
not predict the rotation curve about a replacement centre.

A second test leaves the cut at 0.5 and asks what fraction x of the
untagged gas in one higher-ranked aperture would need to be relabelled
at fixed gas mass. The resulting fraction is L + x(1 − L). The smallest
tie occurs at x = (0.5 − L)/(1 − L). The strict inequality requires
more than this amount for a change. This is a sensitivity calculation.
It does not infer the origin of returned gas, change star formation or
black hole seeding, or establish common ancestry across cosmologies.

## Synthetic controls

The [test](controls.py) compared 1,000 synthetic catalogues at 12,000
choices of threshold, including ties and the adjacent floating-point
values. In the [four illustrative catalogues](controls.json), all
selections persist for cuts in [0.49, 0.55). Just below 0.49 the L13
ΛCDM centre shifts by 2 proper kpc across the periodic boundary.
At 0.55 the L12 QUMOND centre shifts by 5 proper kpc. In the first
case 1/51 of the untagged aperture gas would bring the competitor
to exactly 0.5. These numbers are synthetic. Neither high-resolution
simulation had begun when the job was registered.

## Grammar registration on 2 January 2027

[Job 1921985](binding.json) waits for 1921447. It uses one CPU and
2 GiB for at most ten minutes to check the analysis records. This
registration adds no simulation output. The [previous registration](../g451_beam_ordering_1921545/)
had [zero elapsed time](accounting.psv) when replaced. We checked
the [scheduler request](preflight.json), script digest and submission
arguments. The [initial](before.psv) and [final](after.psv) queues
agree for all eight upstream jobs. There is one pending registration.
The measurement and its tests use revision
`ef2b179bfd1d3d3a3fbfa2558cb638aca99caefd`.
The [analysis suite](suite.txt), [reader tests](reader.txt) and
[isolated run from that revision](staged.txt) passed. The existing
[restart criteria](../../tools/g451_joint_resume.py) are unchanged.
