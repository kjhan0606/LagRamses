# Gravity response at fixed initial conditions, wide L13

Grammar 1775934 compared QUMOND 1775560 and Newtonian gas 1775642.
Both used the same executable, 54 IC files, source tables and registration.
The namelists differ only in use_mond. Both runs advanced 47,600,715
leaves from a = 0.01 to 0.01000222816632185 without regridding, star
formation or sink creation. All reported relative residuals were below
1e-9. Neither run wrote snapshots or backups.

The QUMOND to Newtonian volume RMS acceleration ratio changed from
9.17148390 to 9.17247139. The initial value agrees with the uniform
FFT estimate in peak_parent_tidal_1775924 to eight significant figures.
The final gas energy was 0.3018 percent higher for QUMOND. The gas
masses agreed within 1.1e-14 in relative terms. These numbers describe
one step in a baryon-only background. They do not test local force
convergence or provide a comparison with a CDM halo.

The first audit, 1775653, matched output_policy.txt as a dump. The
replacement excludes this specific record. Cancelled jobs 1775794,
1775795 and 1775801 never started. Their replacements are 1775939,
1775940 and 1775941, respectively. The last job checks the two new IDs.
