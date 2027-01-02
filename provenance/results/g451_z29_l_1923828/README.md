# Both original G451 zooms at redshift 29

The ΛCDM [writer](accounting.psv) finished 320 updates on 32 ranks in
24,349 seconds. The [QUMOND writer](../g451_z29_q_1913546/) completed
180 updates on 64 ranks in 23,092 seconds. The snapshot scale factors
agree at 1/30. The elapsed times include startup, output and verification.

| Quantity | ΛCDM | QUMOND |
| --- | ---: | ---: |
| Coarse step | 1340 | 959 |
| Checkpoint bytes | 16,996,247,312 | 10,989,900,008 |
| Peak hydrogen density in tagged gas (cm⁻³) | 0.04474 | 0.005107 |
| Active stars / cumulative births / sinks | 0 / 0 / 0 | 0 / 0 / 0 |

The [particle counts](header.json) in the ΛCDM header agree with
the HDF5 census. All 51,043,042 particles are dark matter. Both
star counts apply to the full volume. The density maxima can lie at
different positions and do not identify a common galaxy. The two
models use different backgrounds and initial transfer functions.
These numbers alone cannot isolate the effect of gravity or establish
rotation. The paired analysis has Grammar ID 1924292.

Use `python3 -IsB verify.py` for the two compact writer records and
`sha256sum --strict -c bundle.sha256` for the local files. The raw
data listed in checkpoint.sha256 stay on Grammar. The writer and
paired jobs check them there.
