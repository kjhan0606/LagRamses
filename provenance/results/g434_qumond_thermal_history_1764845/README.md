# QUMOND gas thermal history in the shared Group 434 refinement region

Grammar 1764845 compared the verified QUMOND checkpoints from
1764143 and 1764313. The level-8 GRAFIC refinement masks from
the standard-model and QUMOND initial conditions agree cell by
cell after reading their respective headers. The common mask
contains 15,116 of the 256³ parent cells. We sum gas mass,
momentum and energy from the native AMR leaves with cell volumes
as weights. Each region covers the same comoving volume at both
epochs. We subtract kinetic energy before converting the remaining
specific internal energy to physical units.

From redshift 98.246 to 97.496 the mass-weighted RMS peculiar
speed in the initial mask rises from 0.07959 to 0.11127 km/s.
The RMS about the regional bulk rises from 0.05532 to 0.07692
km/s. The mass-weighted specific internal energy falls from
1.64098 to 1.62064 in squared km/s. Multiplying by the square
of the scale factor gives a ratio of 1.00272. For a homogeneous
adiabatic ideal monatomic gas this product is constant. The
comparison includes local compression, shocks and radiative source
terms and gives no attribution to a single process.

The calculation uses the stored gas before any stars formed.
The job wrote only a small statistics file, with no new simulation
snapshots or backups. The manifests refer to the verified original
inputs and receipts on Grammar.
