# Three-arm density comparison and gas resolution at z=85.87

Grammar jobs 1766353, 1766422 and 1766267 completed with exit code 0.
They read the existing matched-epoch ΛCDM, QUMOND and, where applicable,
Newtonian baryon-only checkpoints. The analyses create no new simulation
snapshots. `sites` restricts gas to the same periodic 256³ parent cells
and measures the 15,116 cells belonging to the original fixed ΛCDM zoom
mask. The QUMOND and Newtonian baryon-only runs start from the same
baryon-only fields and expansion history. The ΛCDM run has different
matter content, transfer functions, background and integration settings.

Within the original mask at z=85.87, the gas density averaged in each
parent cell has maximum 1.22179 times its cosmic baryon mean in ΛCDM
and 0.999355 times its cosmic baryon mean in QUMOND. In that QUMOND
realization every parent cell in the selected region is below the mean.
The Pearson correlation of the two density fields in the mask is -0.214.
These figures do not imply a formed galaxy or determine the eventual
QUMOND target. The ΛCDM-selected mask is a conditional comparison region,
not a sample selected independently in both models.

The RMS difference of the two evolved density contrasts over the mask
is 0.0617857. At fixed baryon-only initial conditions and background,
the corresponding evolved Newtonian-baryon versus QUMOND RMS difference
is 0.00034504. The ratio of those two absolute RMS differences is
0.005584. The comparison shows that, at this early epoch and for the
chosen parent-cell mask and normalization, the cross-cosmology density
difference is much larger than the difference between the two baryon-only
evolutions. The ratio is not a variance attribution, probability, or
bound on later gravity effects. Evolved density fields are different and
no force law is evaluated on a common final density.

The `jeans` product measures a gas-only Newtonian Jeans-length proxy
using actual leaves and mass weighting. Within the original fixed mask,
7.17% of ΛCDM gas mass and 12.48% of QUMOND gas mass occupy leaves with
fewer than four proxy Jeans cells. Nearly all of the gas mass in both
models occupies leaves with fewer than eight proxy cells. The proxy does
not supply a QUMOND linear-stability criterion and does not prove or
refute convergence of the AMR gravity, gas dynamics or later galaxy.
The two simulations are at matched scale factor, not matched elapsed
proper time. Neither the mask, millions of AMR leaves, nor the early
finite-density contrast establishes a million-particle galaxy or a RAR.

The `velocity` record additionally compares longitudinal parent-grid
Fourier modes using the initial and final fields. The source and reports
retain the shell definitions, units and caveats. `archive.sha256` verifies
this compact record from the repository root. Original snapshot inputs,
effective namelists and job outputs remain in their recorded GPFS runs.
