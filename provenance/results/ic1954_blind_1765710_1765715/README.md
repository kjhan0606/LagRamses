# IC 1954 fixed-window predictions

Grammar job 1765710 completed all 20 source, geometry and mesh cases in
7m59s. The independent summary, job 1765715, read the checksummed force
tables. The nine common symmetric ray pairs include the major axis.
The three radii are 2.482, 4.468 and 6.454 kpc. The stellar, atomic
(including helium) and molecular masses are 6.350e9, 9.661e8 and
3.835e8 solar masses at the nominal conversion.

|Centre and orientation|QUMOND bend (km/s)|NFW range (km/s)|DC14 range (km/s)|Matched pairs at 0.03 / 0.05 dex|
|---|---:|---:|---:|---:|
|S4G centre, H I axis|6.981|4.697–5.054|4.706–5.690|0 / 0|
|S4G centre, S4G axis|8.338|6.204–6.467|6.209–6.978|2 / 3|
|Survey centre, H I axis|7.185|4.866–5.209|4.867–5.827|0 / 0|
|Survey centre, S4G axis|8.312|6.224–6.486|6.227–6.993|0 / 0|

The table uses the 512³ grid and nominal CO conversion. A positive
speed bend places the middle radius above the linear interpolation
of the two neighbours. At the same geometry and CO normalization,
QUMOND's speed bend exceeds the two halo families in every tested case.
At the nominal CO conversion that ordering survives widening each
model gap by the sum of the absolute changes from 256³ to 512³.
The largest QUMOND speed-bend grid change is 0.139 km/s. These changes
measure sensitivity to the two sampled grids.

Across the centres, orientations, CO normalizations and halo priors,
the 512³ speed-bend ranges are 6.953–8.603 km/s for QUMOND,
4.646–6.633 km/s for NFW, and 4.642–7.119 km/s for DC14. The DC14
range overlaps QUMOND once the geometry is treated as unknown. The
log-acceleration bend relative to NFW also overlaps zero even at a
fixed infrared geometry. The only matched pairs at 512³ appear in the
S4G geometry. None of those pairs passes the same cut at 256³ at
nominal CO. Hence the common sector bend is presently better
determined than an opposing-ray comparison at matched acceleration.

The observer-facing test would require jointly propagating the
kinematic geometry, beam, pressure and streaming. Mass-to-light ratio,
vertical structure, finite box and the CO conversion prescription
remain conditional inputs. Only intensity maps and photometry were
opened. The comparison is to fixed photometric halo families.
[Registered inputs and contrasts](../ic1954_blind_inputs).
