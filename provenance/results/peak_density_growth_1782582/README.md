# Gas density changes in the pilot zoom

Grammar 1782582 ran revision 3a21cf73 on three archived pilot snapshots.
An earlier analysis (1782575) rejected the LCDM header because the GRAFIC
reader had been passed a directory alias as its model identifier. The
corrected call passes the directory separately and checks both cosmologies.
All 70 QUMOND and Newtonian input field hashes agree, as do the executable
hashes. Their namelists differ only in use_mond. The LCDM run has its own
gas and CDM initial conditions and expansion history. The pilot uses the
earlier normalization described in [1780986](../peak_seed_force_modes_1780986/).

The three snapshots have a = 0.01007596192292711. This is QUMOND step 8.
From a = 0.01, we compare each gas contrast with its own initial field in
the same 128³ tagged L14 cells. The code multiplies the snapshot density
by Omega_m/Omega_b before subtracting one. Each region must have complete
coverage without duplicate cells. We average over disjoint blocks, then
subtract the cube mean or remove a constant and three spatial gradients.

| Comoving side in kpc/h | QUMOND rms ratio | Newtonian baryons | LCDM gas | rms(Q−N) / initial rms |
|---:|---:|---:|---:|---:|
|24.414|1.007735|1.007503|1.009396|0.000254|
|48.828|1.007735|1.007503|1.010313|0.000254|
|97.656|1.007735|1.007503|1.010628|0.000254|

These rows subtract only the mean. The last column takes the norm of
the difference, distinct from subtracting the first two ratios. After
removing linear gradients at 24.414 kpc/h, the ratios become 1.007876,
1.007626 and 1.009325. The QUMOND residual field still has a cosine of
0.999999951 with its initial pattern. We fit y = beta x + e for initial
field x and final field y, checking the norm identity for orthogonal e.
For q_minus_n, y is the Q−N difference, so change_rms in that row is
the auxiliary norm of Q−N−x and has no growth interpretation.

This is an Eulerian measurement. Advection, gas dynamics, initialization
and discretization can contribute to the observed change. The small Q−N
difference needs a numerical error assessment before physical inference.
A local ratio at one early epoch cannot forecast galaxy formation.
The observations do not measure a rotation curve.

Grammar 1782601 waits for calibrated Newtonian and LCDM jobs 1782256 and
1782345 and will repeat the three-way comparison. Job 1782602 waits for
1782492 to compare the calibrated QUMOND step-160 and matched LCDM outputs.
Each uses the pinned pilot analysis and checks initial rms values against
[1782549](../peak_density_origin_1782549/). Neither job writes snapshots.
