# Matched initial-condition gravity control

Grammar 1777551 advanced baryon-only Newtonian gravity for nine steps
using the initial fields, cosmological background, physics settings,
code revision, and timestep cap of QUMOND job 1776625. The effective
namelists differ only in use_mond. The runtime audit verified matching
scale factors and time steps, positive gas density and thermal energy,
conserved gas and tracer inventories, and zero phantom-solve iterations.
The step-eight HDF5 checkpoint is 10,653,558,992 bytes. It and the full
rank logs remain at the recorded source run. The archive keeps their
checksums and compact metadata.

The matched-aperture analysis 1777587 compares 343 common centres after
excluding cells within two six-neighbour steps of incomplete level-14
coverage. Both runs passed the same criterion. The positive, background-
subtracted gas monopoles agree to within 0.0335 per cent at every centre
for apertures of physical radii 0.729 and 1.458 kpc. Those percentages
refer to the gas density excess, not the total gas density.

Grammar 1777950 measures the ratio of QUMOND to Newtonian dynamical
monopoles. At either radius the 10th, 50th and 90th percentiles are
approximately 8.64, 8.72 and 8.80. The Newtonian flux divided by its
background-subtracted gas source has a median of 0.99954 at the
smaller radius and 0.999975 at the larger radius. The two tested window
derivatives change the logarithmic QUMOND/Newtonian ratio by less than
2e-8 dex. This last diagnostic measures derivative sensitivity only.

The common apertures are nearby and not independent galaxies. The
accelerations are weighted, signed, background-subtracted peculiar
quantities at z approximately 98.25. The calculation uses a specified
baryon-only GR seed and phenomenological background, not a validated
relativistic MOND cosmology. It does not establish a galaxy RAR or a
converged cosmological prediction. The regular LCDM zoom uses different
initial transfer functions and is a separate comparison.
