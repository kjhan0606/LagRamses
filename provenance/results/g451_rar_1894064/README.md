# Comparing rotation curves from two stellar frames

The [paired reader](../../tools/g451_rar.py) compares the native
gravitational field and gas rotation at the same proper radii in two
cosmological outputs. Each model supplies its own stars, gas, centre,
stellar spin and bulk velocity. The models share an expansion factor
but can have different ages. The reader does not assume that equal
particle IDs or the most massive associations label descendants of
the same region.

## Existing snapshots

Grammar job 1894064 finished in 30 s on one CPU at revision
c48d4d55564cffc5f45e88a844299f90db25e1f9. In the two G451 outputs
at z = 58.832, the whole-box scan found 51,043,042 CDM particle
records in ΛCDM and none in QUMOND. Neither box had a positive-mass
stellar particle. The [output](pair.json) therefore contains zero
stellar frames and zero RAR measurements. The [gas-centred profiles](../g451_followup_rings_1858863/)
remain separate measurements of pre-stellar gas. No hydro simulation,
persistent test snapshot or backup was produced.

## Using the reader on later outputs

After checking the parent manifests, use the two snapshot paths in
a Grammar analysis job with the files listed in [job.sbatch](job.sbatch).
An invocation without group IDs reports each model's available labels.
The labels are the smallest positive-mass stellar particle IDs of
the associations at the requested epoch. Inspect membership, resolution
and contamination independently. Supply both labels after selection.

```bash
python3 -sB g451_rar.py --l "$LCDM" --q "$QUMOND" \
    --link "$LINK_KPC" --min-stars "$MIN_STARS" \
    --l-id "$L_ID" --q-id "$Q_ID" --grid "$LEVEL" "$N" \
    --radii 0.25 0.5 1 2 4 8
```

Radii are proper kpc. Choose the sampling and physical grid extent
for the epoch before inspecting the residuals. The settings in the
test job exercise the catalogue only. Two stars do not establish a
resolved galaxy. A paired measurement needs two selected frames.
An empty result gives no constraint on the RAR.

The Newtonian baryon solve uses gas and current stellar masses.
The sink acceleration is reported separately. Three periodic cutouts
use the same centre. The base grid has N cells per side at LEVEL.
The fine grid doubles N at LEVEL + 1 with the same boundaries. The
wide grid doubles N at LEVEL. We check mass conservation between
the first two and require unchanged native forces and gas velocities.
The cutouts omit material outside each volume. Mesh sensitivity
must be assessed before giving a physical interpretation.

For each radius the two residuals compare the median inward force
and the square of the density-weighted mean azimuthal speed divided
by radius with the empirical RAR of the local gas and stars.
The common table gives QUMOND minus ΛCDM in dex. The fine value
compares both fine grids. The extrema span all nine independent
choices of source grid. The extrema are numerical variations, not
confidence intervals. Equal radii need not have equal baryonic
accelerations.

Rings with missing residuals, central-cell overlap, a radius below
twice the larger of the base spacing and maximum sampled leaf width,
or streaming no stronger than either the radial rms or the azimuthal
dispersion stay in the individual profiles with flags. The common table
omits any radius flagged in either model. The two-cell cut is a
diagnostic floor. No criterion here establishes radial convergence,
kinematic equilibrium, H I selection, gravitational binding or a
common Lagrangian origin.

## Positive and negative controls

The [test fixture](../../tools/test_g451_rar.py) creates two small
temporary HDF5 inputs with identical physical stellar and gas masses,
different stellar IDs and different bulk velocities. It assigns a
threefold gravitational field and twice the streaming speed to the
second model. The measured residual differences recover log₁₀(3)
and log₁₀(4) dex at all three test radii. The prescribed accelerations
test the reader only. They are not predictions of either theory.
Pure radial motion yields no common rings. Tests also reject an absent
selection, reversed models, different epochs and a stale QUMOND field.
All seven [tests](tests.log) passed. Verify the compact archive with
`sha256sum --strict -c artifacts.sha256`.
