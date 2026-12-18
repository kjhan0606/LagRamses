# Astra review: initial-condition dependence in the paired zoom

The goal is a cosmological hydro comparison of LCDM and baryon-only
QUMOND with common primordial phases, followed by a comparison with
observed rotation curves and RAR. The approved baryon-only GR transfer
functions and Lambda-like background define a phenomenological QUMOND
model. They are not a prediction of a validated relativistic MOND theory.

## What the initial local-force ratio measures

In Grammar 1779165 the 729 pc compensated gas-only Newtonian force
window gives a Q-seed/LCDM-seed vector RMS ratio of 4.969e-5 at 343
sites in one early selected region. Both fields use Newtonian gravity;
these inputs have common phases but different transfer functions. The
calculation rescales both initial fields to a common comparison epoch.
It is not a total-force, mass, rotation-speed, observed RAR, or QUMOND
boost ratio. A different density statistic has an archived long-mode
reconstruction, but this does not independently validate the force
kernel or transfer normalization. The numerical size is therefore
conditional on the input model and estimator.

## Controls and next steps

1. Preserve the distinct science initial conditions: LCDM uses its
   baryon and live CDM transfers; QUMOND uses the approved baryon-only
   seed and stated background. The same seed does not make amplitudes,
   velocities or expansion histories identical.
2. Separate force-law effects using the same gas density, velocity,
   thermal fields, background and mesh. The two initial-condition
   choices already have Newtonian and QUMOND initial field solves
   (1780100), but the reported ratios are volume RMS values, not local
   RARs or evidence of galaxy formation. Reuse the existing controls
   before proposing new runs and record source hashes and epochs.
3. Compare observed galaxies separately, using the same 3D baryon model,
   physical radii and observational nuisance parameters for a numerical
   QUMOND solve and an independently constrained CDM halo. Treat the
   baryon-only Newtonian solution as a diagnostic.
4. At production scale, evolve the appropriate parent(s), identify
   corresponding collapsed systems where present, trace the union of
   their Lagrangian regions with a buffer, and measure the realized
   high-resolution census, contamination and force convergence. A
   candidate that does not form in one model is a result to report,
   not a match to force. This procedure does not make the assumed
   QUMOND transfer functions relativistically self-consistent.

The pilot 1775366 matched noise and masks at L8–L10. Its six-cell mask
was a registration experiment, not a complete galaxy Lagrangian region.
One independent check of the extreme local force ratio would compare
signed transfer reconstruction and higher-precision ICs against the same
343 positions and kernel at the actual 100 Mpc/h, z=99 setup. Do not
substitute a transfer-table test from a different box and epoch for it.
