# QUMOND accelerations after eight steps of coupled evolution

Grammar 1755551 (3e980ec) checked the [live meshes](../qumond_livepad_1755533/README.md)
against the original run. All three exported initial density fields agree
exactly when expanded piecewise onto a common 64³ grid. Their eight step
lengths and expansion factors agree. Gas plus stars plus physical black
hole plus radiated mass drifted by at most 5.33e-15 in code mass.

At each epoch we froze each run's own exported density and solved the
periodic equations on 128³ and 256³ uniform meshes. The probe uses a cube
of width 1/8 box centred on the original seed's birth position. The last
force column moves this cube to each run's actual final sink position.
Percentages compare compiled accelerations to the direct cloud average
of the 256³ field. The maximum reference shift was 0.133 percent.

| Mesh | Initial probe | Final probe | Final body | Birth step, one based |
|---|---:|---:|---:|---:|
| Original L5 | 8.70% | 8.17% | 8.26% | 3 |
| Extended L5 | 2.00% | 1.55% | 1.44% | 3 |
| Nested L6 | 0.73% | 0.73% | 0.40% | 6 |

The common probe separates variation in evaluation position from the
numerical comparison. The evolved density fields can differ. This is a
test of the force for each realized source and does not establish a
converged formation history. The [stellar selection](../qumond_aperture_1755558/README.md)
changed with the physical size of the octet. Neither the probe nor this
deliberately broad cloud measures the accuracy of a galaxy rotation curve.

[Acceleration vectors, star counts, masses and reference shifts](live.json)
