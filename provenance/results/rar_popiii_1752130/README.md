# Delayed primordial returns in a restricted stellar population

Grammar 1752130 integrated the 48 combinations of piston, energy and
mixing in [Heger & Woosley 2010](https://doi.org/10.1088/0004-637X/724/1/341),
[VizieR J/ApJ/724/341](https://cdsarc.cds.unistra.fr/ftp/J/ApJ/724/341/ReadMe).
We used the existing checksum-matched public Table 8 as a read-only
input. We thank CDS, Strasbourg for VizieR. No original table is distributed.
The independent lifetime model interpolates log lifetime against log mass
from the no-mass-loss tracks in [Schaerer 2002, Table 4](https://arxiv.org/pdf/astro-ph/0110697#page=8).

As recommended in the Astra review, the Salpeter number law is normalized
by birth mass over 10–100 solar masses only. Gross elemental masses are
linear between adjacent tabulated masses. The integrator splits each bin
at both lifetime boundaries and deposits the listed ejecta once at death.
All 48 trials passed the comparison of eight successive intervals with a
single 40 Myr interval for 11 tracked elements, other metals, total listed
gas, total metals, kinetic energy, event count and the inferred mass balance.
The interval of 9.445 Myr comes from the second integrated L4 cooling
clock in 1752049. It is a timing example, independent of the birth
composition of that earlier experiment.

For the illustrative S4 piston, 1.2 Bethe and zero mixing, the listed
gas and metal fractions are 0.51435 and 0.04487 at that interval and
0.76993 and 0.05483 at 40 Myr. The balance 0.23007 is inferred from
the listed isotopes. No measured remnant mass or exact zero for omitted
isotopes is implied. The report uses solar masses per initial solar mass
and erg per initial solar mass. Energies are asymptotic kinetic energies.
No gas coupling efficiency was fitted.

The calculation is offline. It does not extend the enriched IMF or its
Type Ia, radioactive or wind prescriptions to primordial stars. A live
implementation must distinguish explicit zero from missing composition,
handle enriched gas below the positive grid separately, and retain the
existing enriched control. The explosion choices and the IMF are
sensitivity assumptions. No stellar history was installed in lagRamses.
