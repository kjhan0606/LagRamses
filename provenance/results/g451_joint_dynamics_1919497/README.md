# Force and motion in the matched G451 RAR

At each common baryonic acceleration, the measurement splits the
projected residual into three logarithmic differences. The first
compares the native radial force with the empirical RAR. The second
compares gas streaming with the native force. The third measures how
the line-of-sight fit changes the inferred streaming acceleration.
The streaming term can include several dynamical effects, such as
pressure support, radial motion and time dependence.

Both models at both resolutions use the proper relative force when
it is positive and available at each endpoint. Otherwise the
measurement uses the same peculiar-force convention for all four
profiles and labels it in the output. Each term uses the same radius
interpolation and source grid as the projected residual. The change
along the interval uses each sightline at both ends. Reported ranges
span the tested meshes and sightlines. The associated terms sum to
the projected residual along each individual track.

Grammar analysis job 1919497 follows registrar 1919470 with revision
a81d092c2f318359f245ead7499cc40252a481c0. The replacement preserved
the production writers, both resolution planners, and the existing
low-acceleration interval criteria. The previous observer 1919472
was cancelled with zero runtime. The 127 regression tests include a
synthetic case with opposite signs for the force and projected contrasts,
and a check of the summed terms across the interval. The isolated
scheduler exercise also registered the next comparison after an
unsupported interval. Production measurements await native outputs.

[Binding](binding.json), [accounting](accounting.psv), [before](before.tsv),
[after](after.tsv) and [source hashes](sources.json).
