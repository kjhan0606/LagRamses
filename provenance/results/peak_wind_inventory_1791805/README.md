# Young winds in the common enriched source table

Grammar 1791805 verified that the enriched yield and history files
for the q_PP ΛCDM and QUMOND runs have the same hashes as the
[centered test](../peak_qmpi_1791797/). The primordial extensions
in the early zoom binaries differ. Both early files predate any
star formation. These measurements apply to the common table.

The independent integration reproduced all twelve positive-metallicity
events on the continuous trajectory. The calculation used the Kroupa
mass fractions over 0.08 to 600 solar masses, the nearest source
mass intervals from 2 to 600 with a split at 40, and linear interpolation
in age. The first terminal event in the table is at 1.901 Myr.
[grid.csv](grid.csv) therefore contains cumulative winds only.

The three columns ending in per_initial give mass per unit initial
stellar mass. The tracked term sums the nine elements heavier than He.
The unassigned term subtracts the eleven tracked elements from the
wind mass. The code counts both terms in its total metal field.
The two Z columns divide the corresponding metal masses by the wind
mass. The unassigned fraction uses total metal mass as its denominator.

At the lowest input Z of 1e-11 the tracked wind fraction at 15 kyr
is 1.225e-11. Adding the unassigned term brings it to 8.335e-4.
Only 4.129e-12 of the initial stellar mass has left in winds.
At 1 Myr the effective fraction is 9.968e-6. The other knot with
a majority contribution from unassigned mass is Z = 1e-4 at 15 kyr.
The results describe the table convention. They do not determine
the species of the residual or the cooling response.

The [mixed builder](../../../simulation/snrt/tools/build_parsec_mixed_lowmass.py)
constructs a twelfth mass component for lower masses and imports
upper mass histories. The [upper mass wind builder](../../../simulation/snrt/tools/build_parsec_pair_feedback.py)
balances the total lost mass and the endpoint element yields.
The [runtime](../../../patch/lagRamses/stellar_enrichment_contract.f90)
counts that residual as metal. Resolving its physical composition
requires independent information about untracked elements.
The next paired test should bound the sensitivity of cooling to
this term at fixed mass, momentum and energy, before changing
production abundances or the primordial transition.
