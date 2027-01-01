# How much gas could supply a stellar particle at only one resolution?

The [birth ledger](../g451_birth_mass_1923324/) measures accepted
births. The [gas census](../../tools/g451_sf_coverage.py) now includes
cells without an accepted birth. Each comparison holds the gas field
fixed and uses two candidate event masses. We use the same gas fraction
of 0.1 of the initial mass per element in both cases. At fixed mean
density the L13 initial element has one eighth of the L12 mass. The
half-cell limit therefore requires 114.93 or 919.43 solar masses of gas.

The [code](../../tools/g451_sf_coverage.py) first selects cool, dense
leaves with more than half the gas tagged. We count leaves below
level 20 separately. At level 20 we group the remaining cells by
whether they can supply neither event, only the smaller event, or
either event. Equality at the mass limit passes. We report gas mass
and the fraction of the nominal local star formation rate in each
group. With constant efficiency per free-fall time, the
[non-virial prescription](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/star_formation.kjhan.f90#L993-L1029)
gives a weight proportional to cell mass times the square root of
density at a single epoch. The final ratio divides the weight of
cells able to supply only L13 by the weight of all L13-eligible
cells. An empty denominator gives null.

At [redshift 39](../g451_stellar_watch_1923742/) neither model had
any cell above the density cut. The conditional ratio is undefined.
The statistic cannot measure a change in the realized stellar mass,
since feedback, refinement history and random draws can all change
between runs. The [20 tests](tests.txt) include synthetic gas on
both sides of the two mass boundaries. The new result is under
`gas_refinement.birth_mass_census` in analyses using revision
3046bb9ca or later. Jobs pinned to earlier source revisions keep
their original outputs.
