# Group 480 white noise in parent-selected regions

Grammar 1758840 at b04bc156 compared the completed L8–L11 white-noise caches in the two z = 49 zoom preparations. The [analysis](../../tools/g480_members.py) checked cache hashes and logged grid layouts before and after reading. It used the [parent at z = 0](../ngc1744_parent_1758264/README.md) and the [five-radius trace](../ngc1744_regions_1758353/README.md). No observed velocities entered.

Of 2,930 parent particles, 1,170 lie inside R200c for all five centres, 34 change membership and 1,726 lie outside for all five. The individual spheres contain 1,184–1,190. At full refinement these individual selections correspond to 606,208–609,280 L11 sites or 4,849,664–4,874,240 L12 sites. These estimates assume unchanged membership. Only the evolved halo can establish the actual count. The inner selection combines all particles within 9.38 kpc of any centre and overlaps the other samples.

| Shared noise level | Correlation inside all five spheres | Relative RMS difference | Correlation shifted one cell along x |
|---|---:|---:|---:|
| L8 | 1 | 0 | 0.01509 |
| L9 | 0.999969 | 0.007897 | −0.00440 |
| L10 | 0.999994 | 0.003374 | 0.00095 |
| L11 | 0.999998 | 0.001879 | 0.00154 |

The 48 inner parent cells have an L11 relative RMS difference of 0.001924. Registration is strong but the two preparations differ slightly. This test excludes the new L12 noise and does not establish agreement of the displacement, velocity or evolved acceleration fields.

[All selections](shared.csv) · [Parent IDs, unshifted cells and membership counts](labels.npz) · [Input hashes](parents.sha256)
