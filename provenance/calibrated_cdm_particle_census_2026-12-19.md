# Initial CDM resolution classes for the calibrated zoom

The calibrated ΛCDM reader 1781289 initializes CDM particles at GRAFIC
levels 8 through 14, while its hydrodynamic namelist allows AMR level 15.
The older particle census assumed that the finest initial level equalled
the AMR cap, and therefore could not use this reader as a provenance
source. The updated `lcdm_zoom_halo_particles.py` accepts the calibrated
reader's verified initial-level census and separately checks that the
finest initial level does not exceed the AMR cap. It requires a complete
unit-volume tiling, the recorded total CDM count and the existing
per-class mass and whole-domain conservation checks in the snapshot.
The calling workflow must verify the reader's provenance manifests.

The actual calibrated summary reports 49,970,817 CDM particles across the
box, including 31,772,728 initialized at level 14. The initial seven-level
particle counts tile the periodic box exactly. These are whole-domain
initial counts, not membership in a galaxy or evidence that any galaxy
meets the million-particle target.

Seven synthetic and archived-input unit tests passed, including tests for
an AMR cap finer than the initial IC, an inconsistent total, an invalid
cap and an incorrect completion marker. Grammar 1782615 completed and checked
the adapted code against a pilot HDF5 snapshot and the actual calibrated
reader, reproducing all seven global mass-class counts. The pilot and calibrated IC refinement maps match byte for byte at
all seven levels; the pilot has a different primordial amplitude. The
one-kpc sphere in the job is only an arbitrary code-validation aperture,
not a measured halo. No new simulation snapshot or backup is scheduled.

When a real z=0 or other selected-epoch halo catalogue becomes available,
the halo centre, radius, stellar membership, contamination and radial
force convergence must be measured from that evolved system. The R200c
CDM count by itself is not the number of particles in the galaxy. QUMOND
requires a separate stellar-particle and gas-resolution assessment because
the baryon-only calculation has no CDM particles.
