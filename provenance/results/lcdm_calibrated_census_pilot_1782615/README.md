# Calibrated CDM initial-class census on a pilot snapshot

Grammar 1782615 completed in 37 seconds with exit code zero. It read the
existing ΛCDM pilot snapshot 1776871 and the calibrated initial ledger
1781289. The seven initial refinement maps are identical. The pilot and
calibrated fields have different primordial amplitudes, so the pilot is
used only to exercise the mass-class census.

The whole snapshot has 49,970,817 CDM particles. Their seven initial
mass classes match the calibrated ledger exactly, including 31,772,728
level-14 particles. The implementation also applies the existing checks
of cosmological units, positive masses, periodic positions and conserved
per-level counts. This tests classification on one actual early snapshot.

The code tested a one-kpc sphere centred on the box centre. That sphere
is arbitrary: it is not an identified halo or galaxy, and its count must
not be cited as a galaxy's million-particle qualification. The archived
input and artifact manifests refer to the full run and snapshot paths;
only compact records are copied into this directory.
