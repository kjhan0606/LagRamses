# Can changing the decision thresholds recover both model families?

Grammar 1757031 at b91e1b8f. None of the 36 metric and domain
combinations reaches the proposed joint target. Even allowing
retrospective tuning, a common signed-distance threshold pair across
both ages and halo shapes fails for all six C1 decompositions.

| Input features | Worst QUMOND row cap | Worst halo row cap |
|---|---:|---:|
| Local bends | 0 | 17 |
| Slope plus bends | 91 | 61 |
| Full | 3 | 10 |
| Mean and slope | 8 | 8 |
| Mean | 2 | 3 |
| Slope | 16 | 66 |

Each entry is out of 576. The target is 461 in **every** row, allowing
28 or fewer errors in each. These counts describe a different decision
rule from the earlier family acceptance radii. They are neither total
correct counts nor classification rates for observed galaxies.

For the full vector, permitting age-specific cuts raises the 35 Myr
caps to 191 and 180, and the 85 Myr caps to 385 and 341. Removing
the four-zone input and comparing QUMOND with spherical inputs alone
across both ages gives 387 and 180. Neither change suffices. Conditional
rank ordering cannot substitute for a transferable decision rule.
Keep real speeds withheld. Future evaluation needs independently
constrained halo and response distributions and new simulated systems.

[Empirical caps](products/ceilings.csv)

## Scope

This is a retrospective diagnostic using the truth labels to find the
most favourable cuts within one restricted class of decision rules.
These cuts cannot be used for validation. The test does not bound all
classifiers or the information in the spectra. It checks whether a
single signed score per observation can be rescued by threshold choice.

## Construction

Use nearest halo distance minus nearest QUMOND distance for each
[decomposition](../ddo133_c1parts_1757018/README.md). Call QUMOND above
the upper cut, halo below the lower cut and abstain between. For each
true source and age row separately allow at most 28 wrong decisions
out of 576. Require at least 461 correct decisions per row.

For the QUMOND decision the smallest permitted upper cut is the largest
29th-highest halo score across halo rows. Otherwise at least one halo
row would have 29 false positives. Similarly the largest permitted
lower cut for the halo decision is the smallest 29th-lowest QUMOND
score across QUMOND rows. Ties at a cut are excluded. If the permitted
ranges overlap, a common midpoint can satisfy both targets.

The caps are worst-row correct counts at the separately most permissive
cuts. The all domain includes both epochs and all four input sources.
The age domains fix an epoch. Each named halo domain compares only
that family to QUMOND over both epochs, retaining the original template
library. Each domain allows new cuts. The original summary, ROC, fold
and threshold tables must reproduce byte for byte.
