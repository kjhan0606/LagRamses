# Dwarf parent selection before the 512³ catalogue

The [DDO 133](../ddo133_parent_screen_1755010/products/scenarios.csv)
and [DDO 52 and DDO 154](../rar_zoom_mass_selection_20261203/photometric_mass_budget.csv)
tables set the target intervals. Use their parent-convention total M200c.
No selection uses a rotation speed, a target quadrupole, a gas response
or a measured halo shape. All candidate rankings remain provisional.

## Selection rules

1. Use the periodic 25 Mpc/h one-fluid parent at z = 0. Keep HOP settings
   fixed at outer, saddle and peak thresholds 80, 200 and 240. Report HOP
   groups from 100 particles. Use the periodic circular mean as the initial
   centre. Include all particles within 1 Mpc when finding the first
   bracketed downward crossing of 200 times the critical density.
   The earlier HOP member mass floor of 5 × 10¹⁰ solar masses would
   preferentially discard dwarfs even in a finer parent. Remove it.
2. For tracing, require both 500 HOP members and 500 equivalent particles
   within R200c. Keep the 100-particle comparison solely for sensitivity
   to resolution. Dwarf masses in the coarse box cannot qualify on that
   comparison. Neither threshold justifies internal force measurements.
3. Treat each combination of stellar light and mass normalization as
   one scenario. Take its range over nine offset combinations and its
   nominal mass at zero offsets. Select at most 12 eligible haloes in
   the interval by absolute logarithmic mass distance. Break ties by
   ascending group ID. Require at least three for a trace list.
4. Also publish a common list if at least three haloes fall within all
   intervals of the same galaxy. Rank by the largest absolute log offset
   from the nominal masses. This is equivalent to ranking by log distance
   from the geometric mean of the extreme nominal masses. Do not widen
   intervals to manufacture an intersection.

## Interpretation

DDO 52 permits a common interval of about 3.96–4.10 × 10¹⁰ solar
masses. DDO 154 has disjoint ranges for its two photometric estimates.
The six DDO 133 choices have no common intersection. Report separate
lists and sensitivity to the adopted light model. A halo appearing on
several lists is one object. Reuse its trace and count it once in
population statistics. Distinct photometric estimates of one galaxy
do not increase the observed sample size.

The reference routines are [mass measurement](../../tools/rar_dwarf_so.py),
[ranking](../../tools/rar_dwarf_rank.py) and
[particle tracing](../../tools/lcdm_z0_candidate_lagrangian_trace.py).
The rank table uses the galaxy name for a shared list and the galaxy
plus an underscore and the scenario name for individual lists.
Check the existing five-centre stability, neighbour and contamination
criteria before selecting a production region. Document any revisions
to these criteria and keep the original ranking available.
