# NGC 5068 with both H I maps and both reference frames

Grammar 1752849 completed on grammar015 in 5 s at revision
[1e21bf4](https://github.com/kjhan0606/LagRamses/tree/1e21bf404a510a1dfd03fe8adecd6e28f19720d6).
The six [field tasks](../mhongoose_nfield_1752801/README.md) passed
the checksum, Newtonian superposition and independent reconstruction
of the logarithmic bends from the speed profiles. The analysis uses
no measured rotation curve.

## Opposing sides

All nine triplets have H I support in both maps. No triplet survives
the separate angular mask across every centre and plane. Even without
the mask, no triplet passes 0.03 or 0.05 dex at stellar M/L 0.5 in
any of the six choices of centre and plane after pooling the two maps
and two frames on either grid. No common positive constant M/L can
restore the 0.05 dex match for any of those individual choices.

At the S4G photometric centre all nine triplets have positive inward
baryonic forces on all required opposing rays. Minimizing the maximum
discrepancy over triplets gives the following values in dex. The last
column is a lower bound with an arbitrary positive constant M/L.

| Plane | Mesh spacing | M/L 0.5 | Free M/L |
| --- | --- | --- | --- |
| Inner | 250 pc | 0.16237 | 0.15057 |
| Inner | 125 pc | 0.19773 | 0.17985 |
| Outer | 250 pc | 0.18451 | 0.17663 |
| Outer | 125 pc | 0.14617 | 0.14346 |
| Both | Both | 0.19773 | 0.17985 |

For the combined choice the best triplet spans 8, 40 and 72 arcsec.
The innermost radius is only 202 pc. At the published ring centre
no triplet retains inward baryonic acceleration everywhere at M/L 0.5
even in the outer plane, where the sector mask admits all nine.

## Median acceleration profiles

A second diagnostic measures the middle log median radial acceleration
minus the interpolation in log radius. Both models must point inward
at all 64 angles at all three radii. At the photometric centre eight
triplets meet the condition in all 16 combinations of the two planes,
maps, frames and grid spacings. Only the triplet at 24, 56 and 88 arcsec
retains the same sign of the paired QUMOND minus NFW difference.
The difference ranges from −0.01929 to −0.00771 dex. The maximum
change in the difference across grid spacings is 0.00787 dex.
The individual QUMOND and baryons plus NFW ranges are
[−0.02104, 0.00638] and [−0.00174, 0.01638] dex, respectively.
The ranges overlap. No triplet has disjoint ranges across both planes
at the photometric centre. At 72 arcsec a separation of 0.00910 dex
occurs with the outer plane and optical centre alone. Allowing both
planes removes the separation. No triplet qualifies in all 48 cases.

The numbers constrain the selection and the sensitivity to assumed
geometry. The paired sign alone does not establish discrimination
or a preference from observations. The analysis treats both planes
as alternatives and retains the complete source mass in each.

## Tables

In [summary.csv](products/summary.csv) and [triplets.csv](products/triplets.csv),
mesh 0 pools both grids, plane both combines both orientations, and
origin all combines all three centres. Counts include all nine triplets,
with masks reported separately. A blank lower bound indicates failure
of the relaxed feasibility check even at 12 dex. A blank shape range
means incomplete inward sampling. A positive gap is the separation
between the two ranges when inputs vary independently. A negative
gap indicates overlap. Ranges are finite variations of the inputs,
without a probability model or confidence level.
