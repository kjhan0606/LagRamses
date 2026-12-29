# Sensitivity of the G451 gravity field to the longest density waves

Removing the six fundamental Fourier modes of the gas density reverses
the sign of the relative gravitational acceleration at G451. At the
density peak selected in the QUMOND parent, the relative acceleration
remains inward. This result holds at the four measured epochs and at
all three aperture radii. The Newtonian field of the same gas shows
the same pattern of signs. It follows that the reversal alone cannot
identify a signature of modified gravity.

## Controlled calculation

[Fable suggested](../../reviews/paper4_fable_astra_20261229/followup.md)
changing the source of the QUMOND field equation to test whether the
box scale determines the local acceleration. Grammar job 1884696 read
four existing G451 QUMOND checkpoints. The job used one CPU for 212 s
and made no new snapshots. We summed mass, momentum and mass times
acceleration from the leaf cells into 256³ base cells. All four outputs
contain gas without stars, sinks or dark matter particles.

For each epoch we used three periodic sources. We took the gas density
contrast as measured, removed the three pairs of Fourier modes with
wave vectors of length 2π/L, and kept these six modes alone. Each source
has zero mean after subtracting the mean density. All three implied
mass densities are positive. For each source the [finite-volume
solver](../../tools/peak_uniform_force.py) first solves the Newtonian
Poisson equation. It then evaluates the divergence of the QUMOND flux
on the cell faces and solves the second Poisson equation. We used the
simulation's simple interpolation function, a₀ = 1.2 × 10⁻¹⁰ m s⁻²
and zero imposed external field.

We kept the actual gas masses and positions fixed when measuring the
response. Within each [aperture](../g451_expansion_1884603/), **r** is
the proper position relative to the gas centre of mass and **g** is
the peculiar acceleration relative to the mass-weighted mean. We define

    C = −Σ m (r · g) / [H(a)² Σ m |r|²].

Positive C means that gravity acts to reduce the relative expansion
of the gas. A uniform acceleration cancels. C describes the gravitational
contribution to the change in the expansion rate. The instantaneous
expansion rate itself can remain positive.

## Response at a radius of four parent cells

The same 257 comoving cells around each centre enter every row.
The columns give C for QUMOND. At redshift 48.982 the radius is
11.58 proper kpc. The final column gives the relative RMS difference
between the recalculated full field and the stored accelerations,
after removing their respective mass-weighted means.

| Site | Redshift | Full | Without six modes | Six modes alone | Relative RMS difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| G451 | 84.471 | −0.004090 | +0.003289 | −0.004458 | 1.88 × 10⁻⁴ |
| G451 | 71.082 | −0.007401 | +0.008198 | −0.008794 | 2.39 × 10⁻⁴ |
| G451 | 58.832 | −0.013874 | +0.018591 | −0.017639 | 2.98 × 10⁻⁴ |
| G451 | 48.982 | −0.024339 | +0.037211 | −0.032515 | 3.07 × 10⁻⁴ |
| QUMOND peak | 84.471 | +0.062796 | +0.045415 | +0.040120 | 1.08 × 10⁻⁷ |
| QUMOND peak | 71.082 | +0.171668 | +0.149648 | +0.078562 | 9.54 × 10⁻⁸ |
| QUMOND peak | 58.832 | +0.414377 | +0.378550 | +0.156167 | 7.13 × 10⁻⁸ |
| QUMOND peak | 48.982 | +0.857982 | +0.799327 | +0.285219 | 5.03 × 10⁻⁸ |

At redshift 48.982 the ratio of C without the six modes to C with
the full source is 0.961, 0.932 and 0.877 at the QUMOND peak for
radii of two, four and eight cells. QUMOND is nonlinear. For example,
the separate projections at four cells would add to 1.08455, whereas
the full source gives 0.85798. The ratios describe sensitivity to
removing modes from the evolved density. They cannot assign a fraction
of the historical growth to a set of initial modes.

At G451 the mean gas density contrast at four cells changes from
−0.00447 to +0.00174 when the six modes are removed. The corresponding
Newtonian C changes from −0.002240 to +0.000874. The sign also changes
in the 2,015 original cells taken together. This Newtonian calculation
uses the same baryons with no CDM and serves only as a force diagnostic.

## Connection to the expansion measurement

Write D for the [instantaneous expansion rate in units of H](../g451_expansion_1884603/).
For fixed gas parcels, let **u** be the peculiar velocity relative to
their mean. With only gravity and the Hubble drag term in the peculiar
equation of motion, differentiating D gives

    dD/d ln a = Σ m |u|² / [H² Σ m |r|²] − (D − 1)(d ln H/d ln a + 2D) − C.

We evaluate the right side on each coarse snapshot. At the QUMOND
peak and radius four, the full source gives −0.383 and −0.796 at
redshifts 58.832 and 48.982. Removing the six modes gives −0.347 and
−0.738. The measured change in D divided by the change in ln a is
−0.557 over that interval. At G451 the full source gives +0.0123
and +0.0213, compared with the measured interval value +0.0165.
Removing the six modes gives −0.0202 and −0.0403. The comparison
checks signs and scales. Pressure, unresolved motions and exchange of
gas across a fixed aperture prevent an exact test of the time evolution
with this expression.

## Numerical checks and scope

The [analysis](../../tools/g451_mode_forces.py) recovered the discrete
plane-wave solution, separated a known mixture of Fourier modes and
checked the projection in a linear force field with a uniform offset.
Across all sources and epochs the maximum relative Poisson residual
was below 2.25 × 10⁻¹². The largest absolute error in adding the two
Newtonian projections was 1.17 × 10⁻¹⁵. The [batch script](job.sbatch)
checked the [simulation records](qumond.sha256) and the checkpoint
hashes. The [output table](mode_forces.json) includes the stored
accelerations, the kinetic term, the mass-weighted projection and
the residuals. The [manifest](artifacts.sha256) covers the compact files.

This experiment holds the density history fixed and alters only the
instantaneous source. Long waves could have influenced the growth of
shorter waves before any of these outputs. The agreement on the parent
grid does not establish force accuracy on an AMR disc, convergence with
box size, or a prediction for the radial acceleration relation.
