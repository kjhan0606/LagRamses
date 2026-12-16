# Group 434 parent-grid gravity and pressure at z = 94.52

Grammar job 1766672 finished in 4 minutes 27 seconds with exit 0 and
6,345,212 KiB peak RSS. All input and artifact hashes passed. The
analysis read the three verified HDF5 snapshots from jobs 1765207
(LCDM), 1764616 (QUMOND) and 1765503 (Newtonian baryon-only). It
wrote one JSON table with no simulation snapshots or backups. The
first submission, 1766667, stopped at input validation because it
expected the QUMOND completion marker on the Newtonian control.
Revision 772fa0ec uses the actual Newtonian marker and checks the
paired snapshot manifests.

We project leaf mass, momentum, ideal-gas thermal pressure and gas
mass times the recorded gravitational acceleration onto the common
periodic 256³ grid. The momentum and gravitational acceleration are
mass-weighted. The thermal acceleration uses the centered gradient
of the volume-averaged pressure divided by the coarse gas density.
The executable's recorded units give a physical cell width of
1.514945 kpc. After accounting for the earlier analysis's 1.517738
kpc conversion, all six unsmoothed mass-weighted velocity-divergence
values reproduce [job 1766394](../g434_matched_inflow_1766394/README.md)
to a relative tolerance of 1e-10. A periodic synthetic pressure mode
with an exactly counteracting gravity term recovered cancellation at
all three smoothing widths.

The following means use the top 1 per cent of parent-grid gas
densities within the identical geometric zoom mask. The density rank
is evaluated separately for each history and smoothing width.
A positive source is a contribution toward increasing compression.
The table uses unsmoothed fields.

| History | Gravity source (Myr⁻²) | Thermal pressure source (Myr⁻²) |
| --- | ---: | ---: |
| LCDM | +3.03146e-4 | −5.97819e-8 |
| QUMOND | −5.01561e-6 | −7.32153e-14 |
| Newtonian baryon-only | −1.17764e-7 | +5.95353e-14 |

Signs of the gravity contribution survive Gaussian smoothing over
one and two parent cells. In the full zoom and dense subsets the
magnitude of the mass-weighted projection of the pressure source
onto the gravity source is below 0.00019 times the gravity norm
squared for all tested cases. The net of the two source terms
confirms gravitational compression in the dense LCDM cells and a
diverging gravitational contribution in the two baryon-only histories
at this epoch. The baryon-only dense cells still occupy a low-contrast,
slightly underdense region. Their mutual comparison shares initial
baryons and expansion. The LCDM comparison includes the different
initial density and velocity transfers, CDM and expansion history.

These terms use resolved coarse pressure and recorded gravity.
The diagnostic omits unresolved momentum stresses, advection,
Hubble drag, local pressure-floor and thermal-source ledgers. It
places no bound on pressure support in dense gas on native fine
leaves. It also cannot determine whether a galaxy has formed.

Grammar job 1766686 repeats the three-history measurement at the
common z≈86 checkpoint. The after-success dependencies cover this
validation job (1766672), the matched LCDM–QUMOND pair (1765635)
and the Newtonian continuation (1766352).
