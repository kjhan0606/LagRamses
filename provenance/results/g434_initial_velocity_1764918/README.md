# Initial baryon velocity contrast in the common Group 434 mask

Grammar job 1764918 completed in 13 seconds and the input and result
checksums passed. The calculation reads the two native level-8
GRAFIC baryon density and velocity fields at \(z=99\). It uses the
same 15,116 marked cells as the matched snapshot audit, with parent
gas density weights. The GRAFIC velocity units are km/s. The
level-8 estimate omits the contribution of fine-grid velocity
structure to the initialized AMR field.

The initial mass-weighted RMS speed in the mask is 12.1864 km/s
in ΛCDM and 0.04819 km/s in QUMOND. The bulk-subtracted values
are 9.6567 and 0.03395 km/s. At the common redshift the
[bulk-subtracted AMR values](../g434_matched_thermal_1764841/README.md)
are 9.8166 and 0.07692 km/s. The markedly different velocity
scales are already present in the parent initial conditions.
Ratios of the native AMR endpoint values to parent GRAFIC values
are not measurements of velocity growth on a common mesh.
