# Paired initial conditions around l_PP

Grammar 1775366 (81417a8d) selected the first LCDM peak in the PP class
of the [frozen catalogue](../peak_zoom_sites_1774962/README.md). The
100 Mpc/h parent at z = 99 uses seed zero (1772889). The L8 noise matches
the parent exactly after translation by (−82, −104, −63) cells. The
two branches have byte-identical noise at L8, L9 and L10 and identical
refinement masks. The six-cell radius is a registration test. It does
not define a complete Lagrangian region. There are 65,752 marked cells
on L10. No galaxy particle count follows from this number.

The L8 zoom and original parent gas density contrasts differ by relative
rms 1.88e−6 for the baryon-only GR seed and 0.01037 for LCDM. The largest
relative rms difference in a gas velocity component is 0.000377 and
0.02362 respectively. Identical random phases do not ensure identical
parent fields after adding refinement. See the [transport check](../peak_pilot_flux_1775380/README.md).
No gravity or hydro evolution was run. The raw products are in
/gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_pilot_zoom_1775366.
Use sha256sum -c artifacts.sha256 here and verify products.sha256 in
the raw directory.
