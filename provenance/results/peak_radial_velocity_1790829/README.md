# Inward gas velocities in the two QUMOND zooms

Grammar 1790829 (9122629c) compared the initial fields at z = 99
with step 8 at a = 0.01007596192292711. Both sites have positive
mean inward peculiar velocities. The mean speed toward the centre
is larger at l_PP, but it increases more at q_PP. The ordering
holds in all four shells at both integration orders. The table uses
16 × 16 samples in the transverse plane. Speeds here are in m/s.
The JSON file uses km/s.

| Site | R (comoving kpc/h) | Initial | Step 8 | Change | Inward mass fraction at step 8 |
|---|---:|---:|---:|---:|---:|
| l_PP | 24.414 | 2.1017 | 2.2938 | 0.1921 | 0.834 |
| l_PP | 48.828 | 4.1969 | 4.5805 | 0.3836 | 0.832 |
| l_PP | 97.656 | 8.3902 | 9.1572 | 0.7670 | 0.831 |
| l_PP | 195.313 | 16.7769 | 18.3105 | 1.5336 | 0.832 |
| q_PP | 24.414 | 1.4877 | 1.7007 | 0.2131 | 0.816 |
| q_PP | 48.828 | 2.9707 | 3.3961 | 0.4255 | 0.816 |
| q_PP | 97.656 | 5.9387 | 6.7892 | 0.8506 | 0.816 |
| q_PP | 195.313 | 11.8734 | 13.5739 | 1.7005 | 0.816 |

At R = 97.656 comoving kpc/h, the mean density contrast inside R
minus that in the shell reaches 4.72e−8 at q_PP and 3.30e−8 at l_PP.
Thus the larger central excess does not select the larger mean inward
velocity. At the smallest R the excess decreases at both sites even
as the inward velocities increase. These small differences do not
establish that either region is bound. The two selected locations
sample different environments. These are early gas motions before
disc formation and give no galactic RAR measurement.

## Measurement

The two zooms use the same parent volume. At each site we centre
spherical shells on the registered mesh vertex at both epochs. The
shell extends from R to 2R. We subtract the mass-weighted mean gas
velocity inside 2R. Then we project the residual peculiar velocity
onto the inward unit vector at each cell centre and average over
shell mass. We use the fractional volume of each cell within the
shell. The sign convention is positive toward the centre. The
fraction counts mass with a positive projection.

The initial fields are the GRAFIC baryon velocities in km/s. At the
output we divide the three conserved momenta by gas density and
convert with the recorded length and time units. The bulk velocity
is computed separately at each epoch and radius. The reported change
compares fixed volumes, not individual fluid elements. Neither the
Hubble expansion nor the area integral for a mass flux enters the
measurement. The four measurements share a centre and correlated
velocity structure.

The script checks a uniform translation and a homologous contraction.
It also reproduces the available density contrasts from
[1790573](../peak_paired_shells_1790573/). The latter check covers
both initial fields and the first site's evolved field. The two
integration orders test the cell fractions only. They do not test
the resolution of the force or the time integration.

## Follow-up

Grammar 1790832 uses the same revision in qnl mode after the paired
density comparison 1790607 passes. It compares each QUMOND result
with its Newtonian gas control and with ΛCDM at the same scale factor.
Only the gas control shares the initial density and velocity fields
and background expansion with QUMOND. Neither comparison has been
included in the table above.

The analysis took 43 seconds and wrote no snapshots. Run
`sha256sum --strict -c artifacts.sha256` here to check the compact
files. Verification of the full inputs requires the GPFS links in
`/gpfs/kjhan/RAR_QUMOND/analysis/peak_radial_velocity_1790829`.
