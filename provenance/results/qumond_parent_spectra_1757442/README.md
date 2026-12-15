# Restricted parent pair at z = 49

Grammar 1757442 completed in 242 seconds on one CPU at revision 92353c1e.
The two archived white-noise cubes agree byte for byte. The common
primordial amplitude and branch-specific velocity factors follow the
[normalization record](normalization.json). The new files cover the
1,418 signed nonzero modes with integer length at most seven in a
25 Mpc/h periodic cube. Aligned block averages give 16³ and 32³
inputs. Both branches use the same fixed refinement window.

The compiled reader checked [4,608 gas cells per branch](gas.log)
including the covered coarse cells. It recovered [4,544 unique CDM
particles](particles.log) only in the ΛCDM branch, with mass
0.843486669279194 in box units. The gas-only branch has Ωm = Ωb.
The refined region replaces 64 parent cells by 512 children, leaving
4,544 leaves. This test reads the GRAFIC data without advancing gravity.
It cannot establish matched halo identities.

The [linear sources](linear_source.json) give 0.634680 km/s RMS
gas minus CDM velocity over this support. The transverse RMS is
1.27 × 10⁻⁸ km/s. In the refined region the [effect of weighting
velocity by density](paired.json) is 0.08597 km/s RMS for ΛCDM,
versus 2.63 × 10⁻⁷ km/s in the baryon-only input. Separate restriction
of the linear fields need not conserve their nonlinear product.

The retained-mode velocity residual divided by its projected rounding
bound is 0.177. The two bands above 16 h/Mpc give 0.279 and 0.302.
The [noise replay](noise_replay.json) therefore cannot exclude last-stage
rounding as the cause by this bound alone. These high frequencies lie
outside the restricted set.

The full solver checkout, 32 GRAFIC files and build logs remain in
/gpfs/kjhan/RAR_QUMOND/analysis/qumond_parent_spectra_1757442.
The [manifest](artifacts.sha256) and both reader manifests verified
there. This directory retains the small measurements and hashes.
No snapshots or backups were requested.
