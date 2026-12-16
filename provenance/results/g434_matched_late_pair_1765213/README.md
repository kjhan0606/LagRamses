# Matched-redshift Group 434 gas comparison at z = 94.5215

Grammar job 1765213 completed with exit code 0:0. The analysis read
the two verified HDF5 snapshots, their original gas GRAFIC records,
and the shared refinement masks. It wrote no new snapshots. The
source runs are [LCDM 1765207](../lcdm_g434_qumond_epoch_1765207)
and [QUMOND 1764616](../qumond_g434_adaptive_1764616).

On the common periodic 256-cubed parent mesh the 26 modes with
1 <= k L/(2 pi) < 2 grow in power by 12.2572 percent in LCDM and
20.8103 percent in QUMOND relative to each run's own parent gas
density contrast at z = 99. The QUMOND-to-LCDM power ratio is
2.376766e-4 initially and 2.557856e-4 at the endpoint. Relative
growth and the absolute power ratio measure different quantities.

In the 15,116 marked parent cells the mass-weighted RMS gas speed
about the bulk velocity is 9.975095 km/s in LCDM and 0.166101 km/s
in QUMOND. Their respective specific internal energies are
1.541550 and 1.540723 km^2/s^2. The initial parent-grid speeds in
the same mask are 9.6567 and 0.03395 km/s. The relative velocity
scale already differs in the inputs.

The elapsed proper times from z = 99 are 1.2267 Myr in LCDM and
3.1007 Myr in the prescribed baryon-only background. These times
follow from the flat matter plus Lambda expansion with no radiation
term. The two arms also differ in matter content, velocity transfer,
and refinement and solver settings. The comparison characterizes the
prescribed histories at a common redshift. The separately initialized
Newtonian-baryon control is needed to estimate the effect of changing
the gravity law at fixed inputs.
