# Paired zoom initial conditions for all six preselected sites

Grammar 1775426 joined the [first pair](../peak_pilot_zoom_1775366/README.md)
and [five further pairs](../peak_pilot_hierarchies_1775412_1775420/).
The jobs in pairs.txt generated L8–10 fields at z = 99 and then measured
the moving flux through the boundary of each [fixed volume](../peak_pilot_flux_1775380/README.md).
The L8 noise follows the same original 100 Mpc/h box under six cyclic
translations. Q and LCDM have identical noise and masks within each pair.
All twelve fine noise files across sites and levels are distinct when
counting one branch. These are local realizations. They do not prescribe
a globally consistent high-resolution random field across overlapping
patches. The labels come from the initial Gaussian selection.

For each of 24 model, site and radius choices, the sign of the initial
rate agrees across the parent and all three nested levels. At q_MM the
LCDM rate changes sign with aperture size at every level. At L10 it is
−2.5283e−4 per Myr at 0.78125 Mpc/h and +1.2778e−4 at 1.56250 Mpc/h.
The magnitude at the smaller radius is 40.3% above the parent estimate.
The largest relative change for the Q input is 0.047%. The Q gas uses
a GR baryon-only transfer. No QUMOND gravity has yet acted on these fields.
The range of changes means a common seed alone cannot ensure a common
initial flow. Preserve all six pilot sites in subsequent comparisons.

[Rates and job identifiers](rates.tsv) · [Signs in parent, L8, L9, L10 order](signs.txt).
Each sign pair gives Q first, then LCDM. Run sha256sum -c artifacts.sha256
here. Raw fields and flux inputs reside under /gpfs/kjhan/RAR_QUMOND
in initial_conditions/peak_pilot_zoom_ID and analysis/peak_pilot_flux_ID.
