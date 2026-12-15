# Distances to heavy particles before collapse

Grammar 1761414 at d6d64e5c uses the continuous branch of the [full step-two particle catalogue](../g480_id_pair_1761061/README.md) and its [verified site mapping](../g480_sites_1761087/README.md). The L11 mass realization has 30,465,513 particles. The early census precedes halo formation. The [inner union and virial intersection](../g480_members_1758840/README.md) refer to five centre choices in the z = 0 parent. They select overlapping sets of initial labels.

The [analysis](../../tools/g480_buffer.py) matches unique integer IDs, verifies each mass count and locates the closest heavier particle (initial levels 8 to 10) to each selected L11 site in a periodic unit cube. It recomputes the returned distances by minimum images and compares three queries to exhaustive searches. One L8 parent cell spans eight L11 spacings. The within-eight count is a descriptive diagnostic.

[Distances](buffer.csv) are in comoving L11 grid spacings. Each region has an arithmetic centre after checking its span on every axis is below half a box. The first heavy radius is measured from that centre. The radii enclosing 50, 90, 99 and 100 percent of selected sites define spheres containing all particle species. The heavy mass fractions use relative masses 512, 64, 8 and 1. These radii are geometric summaries only. They do not stand for the virial or disk radius.

## Measurements

| Selection | Sites | Minimum gap | First percentile | Median | First heavy radius from centre |
|---|---:|---:|---:|---:|---:|
| Inner union | 24576 | 35.16 | 39.34 | 57.42 | 59.17 |
| Virial intersection | 599040 | 12.36 | 25.58 | 58.30 | 62.58 |
| All traced | 1500160 | 12.32 | 22.40 | 55.40 | 69.81 |

No tracked particle has a heavier neighbour within eight L11 spacings. The sphere containing the inner union extends to 47.97 spacings and contains only L11 particles. The sphere containing 90% of virial-intersection sites already includes 189 L10 particles (0.119% by mass). At 99% the heavy mass fraction reaches 15.75%. A sphere around an extended initial patch includes matter outside the traced patch.

The [later global counts](../g480_depth_1761376/README.md) use a separate integration with a different solver tolerance. Neither sample locates contaminants relative to a collapsed descendant. Repeat the periodic search at late times using the descendant centre and the actual radial range of the force analysis. The initial distances do not bound subsequent infall or tidal forces.

Verify with `sha256sum -c artifacts.sha256`.
