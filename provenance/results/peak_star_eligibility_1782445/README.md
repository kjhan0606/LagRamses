# Stellar eligibility in the pilot snapshots

Grammar 1782445 read QUMOND 1776625 and LCDM 1776871 at the same scale
factor 0.0100759619229271. The two source revisions 458ee76b and 7d29fe97
share the stellar routine, constants and units. The analysis follows
the deterministic cuts in patch/lagRamses/star_formation.kjhan.f90
for sf_virial false and T2_star zero. A cell must be a leaf at L14 or
above with tracer fraction greater than 0.5. The hydrogen density must
exceed the higher of 1 per cubic centimetre and 200 times the cosmic
mean. The temperature divided by molecular weight must not exceed 20000 K.

The selected counts reproduce 1777368. All 30114000 QUMOND cells and
30109000 LCDM cells in the selection pass the temperature cut. None
pass the density cut of 37.632 per cubic centimetre. Peak densities
across L14 leaves are 0.18831 and 0.28856 respectively. This is an
early snapshot diagnostic. It does not sample stochastic births or
test metal return from stars.

No L15 octets occur in this pair. The two resolutions coincide by
construction. The synthetic octet tests conservative restriction and
threshold ties. On a refined output the code checks the parent-child
mapping and averages density, three momenta, total energy, metal density
and tracer density before computing specific thermal energy. This
includes unresolved bulk kinetic energy in the coarsened thermal estimate.
