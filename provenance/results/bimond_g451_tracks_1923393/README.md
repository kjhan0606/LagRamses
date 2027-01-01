# Linear motion of the two BIMOND tracer populations

The [scalar solver](../../../patch/lagRamses/bimond_shared.f90) supplies an
acceleration in each sector at all four Runge–Kutta stages. The new
routine `bimond_shared_tracks` advances the displacement and coordinate
velocity of each longitudinal tracer amplitude in the ordinary volume
coordinates. With time variable log(a), the right hand sides are the
coordinate velocity and acceleration multiplied by 1/(a²H). The
accelerations use the evolving four-component scalar state evaluated at
the unperturbed particle labels. This approximation is first order.
The particle displacement and velocity are initialized once and never
reset to a scalar projection.

The [tests](tests.txt) check the analytic free trajectory on the matter
background, a finite interval containing a sign change of relative
mobility, split steps and recovery from an invalid update. An initial
offset in one tracer survives without changing either metric. This is
also a limitation. The tracers do not independently source the fields.

## Synthetic convergence test

We combined equal endpoint amplitudes of the common and relative
responses at three integer wave vectors (1,0,0), (−3,4,1) and (0,0,8).
The [fixture](fixture.py) uses the regular matter solution from lagCAMB
`8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e` at the endpoints.
The two contributions largely cancel in the ordinary displacement.
The [relative Euclidean errors](fixture.json) show why a check of the
scalar components alone can miss an inaccurate ordinary trajectory.

| Steps | Ordinary displacement | Twin displacement | Relative count |
| ---: | ---: | ---: | ---: |
| 32,768 | 3.82e−6 | 3.05e−8 | 7.14e−8 |
| 65,536 | 2.40e−7 | 1.92e−9 | 4.49e−9 |
| 131,072 | 1.50e−8 | 1.20e−10 | 2.81e−10 |

The [synthetic reader check](smoke.json) used the same three nonzero
modes, padded the other rows with zeros, and reversed the HDF5 particle
order. Only the three populated modes were integrated. The maximum
relative displacement error across the two vertex lattices was 1.55e−8
against the analytic projection. The largest relative drift error was
2.78e−10. This file uses an artificial amplitude and synthetic particles.

## G451 calculation on Grammar

[Job 1923393](submitted.txt) depends on the successful completion of
the [native reader 1921361](../bimond_g451_phases_1920970/). Slurm stored
the [script](../../../tests/bimond/music_tracks.sbatch) from lagRamses
`9b0089ac9cd7ec90b6f2ce40a1aa091dd9d970ba` byte for byte. It requests
one CPU and 2 GiB for ten minutes. It writes no snapshots or backups.
Keep the reader input and initial HDF5 output until this comparison ends.

The [calculation](../../../tests/bimond/music_tracks.py) uses all 1,054
G451 harmonics from a = 0.01 to 0.011699877790578905. It compares
65,536 and 131,072 steps with the analytic endpoint at the same
normalization. The reader used earlier scalar tables, so the report
separates reconstruction of that input from integration accuracy.
The two lattices have 32,768 tracers each. Results from G451 are pending.

These tests use equal pressureless backgrounds without vacuum energy.
The amplitudes are chosen for numerical comparison. They provide
neither a primordial normalization nor a stability result. The static
particle reader supplies a step-zero reference. The evolving tracer
module still requires a self-consistent nonlinear gravity and gas
coupling before it can predict a galaxy rotation curve.
