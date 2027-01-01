# Background expansion in the pre-stellar G451 ring accelerations

The archived ring medians give the peculiar acceleration relative to
each tagged gas peak. Let \(R\) be the proper separation of a point on
a ring from a test particle at the peak. The homogeneous expansion adds
\(-(\ddot a/a)R\) to the signed inward component of the relative
gravitational acceleration. We use the expansion history of each zoom.
The relation follows from differentiating the proper separation
\(a\Delta\mathbf{x}\) in the cosmological equation of motion.
[Peacock, Large-Scale Surveys and Cosmic Structure](https://ned.ipac.caltech.edu/level5/Sept03/Peacock/Peacock2.html).

We evaluate \(H(a)\) and \(\ddot a/a\) from matter, curvature, and a
cosmological constant, using the saved cosmology headers. We archive the five required fields from each header.
The [header manifest](snapshot_headers.tsv) records the paths and
checksums of the original headers, verified against the run manifests. The script
recovers the normalized QUMOND ring accelerations and checks the
early QUMOND values against a second analysis of the native checkpoint.
[Paired native forces](../g451_cdm_force_1916958/cdm_force.json) and
[QUMOND evolution](../g451_z39_parent_rings_1917781/native_rings.json).

| Model and redshift | Peculiar inward acceleration in units of \(H^2R\) | Relative inward gravitational acceleration in units of \(H^2R\) |
| --- | ---: | ---: |
| ΛCDM at 48.982 | 0.166 to 0.516 | 0.666 to 1.016 |
| QUMOND at 48.982 | −0.0278 to −0.0261 | 0.472 to 0.474 |
| QUMOND at 39 | −0.0392 to −0.0311 | 0.460 to 0.468 |

Each row includes the rings at 1, 2, 4, and 8 proper kpc. The sum
points inward on all the sampled rings. The outward peculiar
acceleration in QUMOND offsets 5.2 to 7.8 per cent of the background
deceleration. Pressure and noncircular gas motions enter the gas
kinematics separately. We evaluated the relative gravitational
acceleration along the instantaneous radial direction.

The [reproduction script](measure.py) runs with Python 3.10 or later
and prints [relative_gravity.json](relative_gravity.json). The analytic
background term also agrees with a central finite difference of
\(\dot a^2\) to within \(5\times10^{-9}\) in relative value at all three
epochs.
