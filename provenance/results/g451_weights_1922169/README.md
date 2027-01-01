# G451 rotation with different gas weights

At redshift 48.982113 the [L12 gas measurements](../g451_ring_tracer_1916324/)
already show that the mean azimuthal velocity can change sign when the
gas weights change. Neither simulation has stars at that epoch. We will
test the effect again in the stellar frames when both resolutions yield
a common interval of baryonic acceleration.

The [calculation](../../tools/g451_gas_weights.py) keeps the stellar frame,
ring radii and baryonic gravity fixed. The tracer follows gas initially
in the padded G451 mask. Its density can change through dilution by stellar
ejecta. Both weights use the same velocity in each cell. For tracer weight
fraction f, tracer mean T, complementary mean U and total mean V, the
weighted variance includes a contribution f(1−f)(T−U)². We check both
moments against the native ring. Thus |T−V| ≤ σφ sqrt((1−f)/f) for f > 0.
If |V| exceeds σφ and f ≥ 1/2, T has the sign of V. The aperture cut
around a stellar centre does not imply this lower bound on every ring.

We report the shift 2 log10 |T/V| in log rotation acceleration only
when the two means have the same nonzero sign. Missing tracer support
or a sign reversal at any endpoint leaves the four-way tracer comparison
undefined. The all-gas result remains available. Where signs agree,
each endpoint has two extreme speeds. We test all four combinations
on each pair of rings, since varying the weight at the inner and outer
radii can have opposite effects. The log acceleration differences are
linear in log baryonic acceleration along each interpolated segment.
We intersect their strict sign intervals across both resolutions, varying
the three source meshes independently in each model. A common sign for
all 288 combinations covers intermediate mixtures of the two weights.
The result describes sensitivity of native velocities. Rotational support,
projected cool gas, particle contamination and ancestry need separate tests.

## Grammar job 1922169

[Binding](binding.json) to a1c7ec4ce replaces only the waiting analysis
1922037 after 1921447. No new simulation or snapshot was requested.
The [scheduler check](preflight.json) concerns the script alone. Its
estimated start ignores the unmet dependency. The [suite](suite.txt)
and [reader checks](reader.txt) cover 164 tests. The [isolated rehearsal](staged.txt)
reran 54 checks with the files that the job stages from Git.
The registration files are in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_weights_YrZHh9Lz`.
