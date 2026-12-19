# Metal-free stars and AGN heating on eight MPI ranks

Grammar 1791957 (13744e03) evolved two four-step boxes from the
synthetic z = 49 CDM and gas data used in [1766912](../g434_sink_popiii_1766912/).
Both used the [18-field CPU executable](../peak_energy_build_1791684/)
from 1791684 and loaded one black hole. The seed mass of 1e-8 in code
units was added at startup. The total mass check starts after that addition.
Both runs enabled accretion, cooling, heating, stellar feedback and metal
enrichment. There was no further seeding, dust or radiation transport.
Only sink_AGN differs between the decks. No dump or backup was written.

Grammar 1791961 (5896f07c) read the rank logs individually. Each of
the eight ranks recorded positive primordial returns in each case.
For each primordial event the audit compared the stellar debit and
gas mass gain, then subtracted the kinetic energy of the returned gas
from its recorded energy gain. For every stellar transaction it
compared the requested and measured increments in eleven elements.

| Quantity over four steps | AGN off | AGN on |
|---|---:|---:|
| Final scale factor | 0.03014685 | 0.02802058 |
| All stellar transactions | 228 | 204 |
| Primordial transactions with positive mass and energy | 165 | 191 |
| Individual element records | 2508 | 2244 |
| Largest relative discrepancy in a nonzero element increment | 2.74e-13 | 2.09e-13 or less |
| Largest absolute particle versus gas mass discrepancy in code units | 3.02e-21 | 3.42e-21 or less |

With heating disabled the count, total mass and energy of positive
primordial returns agree at the reported precision with the earlier
[serial control](../g434_sink_popiii_1766912/serial_receipts.json).
The MPI test checks local deposits and global balances. It does not
track the same particle ID across a domain migration or restart.

Both calculations had 75 stars at the first heating event, at
a = 0.02455482946. The input inventories and preceding accretion rows
were identical. The heated gas gained 7.70678423e57 erg. The control
gained zero energy from the AGN. The cumulative radiation was
5.70083312e58 erg. The first heat-to-radiation ratio of 0.13518698
agrees with [the earlier one-rank calculation](../g434_seed_pair_1752764/audit_1752813/audit.json).
The [thermal prescription](../../../patch/lagRamses/agn_feedback_deposition.f90)
uses the black hole mass increase, which is 0.9 of the gross accretion
here. Radiation uses gross accretion. The ratio is consequently
0.15 × 0.9 × (3e10 / 2.99792458e10)² for this experiment. Later output
times differ. The differences in final counts are unsuitable for
estimating the effect of AGN heating on star formation at fixed time.

The hydro diagnostic mcons tracks gas mass. At the five pre-AGN
boundaries the sum of gas, stars, black hole and the mass equivalent
of emitted radiation differed from the initial sum by at most 8.33e-16
in code units. Each case excludes 2109 terminal accretion entries from
the cumulative comparison because no subsequent pre-AGN boundary was
recorded. This test does not close the cosmological energy budget.
The exaggerated stellar efficiency and seed are diagnostic settings.
No galaxy rotation or RAR was measured.

Use `sha256sum --strict -c artifacts.sha256` for the compact files.
The original logs are under `/gpfs/kjhan/RAR_QUMOND/runs/peak_l_p3_2ufciB1E`.
The original runs have no restart. The native Population III branch
still requires nrestart = 0 for these ΛCDM sources.
