# Group 451 first hydrodynamic steps

The LCDM and baryon-only QUMOND jobs 1801736 and 1801737 completed the first hydrodynamic steps starting from the matched Group 451 seed at redshift 99. Neither job wrote a snapshot. Grammar job 1801836 checked the logged inventories against the density integrated on the initial grid. Both initial masks cover 30,902,928 fine cells including the padding around the trace. The tagged gas mass agrees with the integral to relative differences of −1.67e−8 in LCDM and +2.43e−8 in QUMOND. The density floor changes no tagged cell in either run.

The LCDM reader counts 51,043,042 CDM particles across the computational domain. The baryon-only reader counts zero. The maximum recorded QUMOND relative solver residual is 9.61e−10. This measures convergence of the discrete equations in the first step. Force convergence at the radii of a resolved galaxy requires a separate resolution comparison.

The two simulation directories are under /gpfs/kjhan/RAR_QUMOND/runs as g451_first_l_1801736 and g451_first_q_1801737. The mass integrals and original manifests are in /gpfs/kjhan/RAR_QUMOND/analysis/zoom_first_mass_1801836.
