# Group 480 heavy particle distances at step 80

Grammar 1761839 completed in 5 h 26 min 13 s using 24f11c4e and build 1761729. The [analysis](../../tools/g480_reach.py) reproduces the initial particle signature and all first 64 mass censuses from [the earlier evolution](../g480_growth_1760858/README.md). The [history](evolution.json) ends at a = 0.12712682, with 30,465,513 particles, no missing or duplicate traced sites and a highest Poisson level of 17. The run retained only the final eight position shards in the run directory and produced no RAMSES dumps or backups.

The [distance table](buffer.csv) follows the [step-two definitions](../g480_buffer_1761414/README.md). Lengths are comoving L11 spacings. Each sphere is centred on its own selection. The mass fraction of heavier particles includes all L8–10 particles in that sphere.

| Parent labels | Sites | Minimum distance to a heavy neighbour | Heavy mass within 90% radius | Within 99% | Within 100% |
|---|---:|---:|---:|---:|---:|
| Inner union | 24,576 | 24.63 | 0% | 0% | 0% |
| Virial intersection | 599,040 | 16.80 | 0% | 3.31% | 13.90% |
| All traced | 1,500,160 | 13.10 | 3.77% | 21.75% | 68.68% |

No tagged site has a heavy neighbour within eight spacings. The sphere enclosing the entire inner union contains 472,879 fine particles and no heavier particle. Large spheres around dispersed labels enclose heavy particles even when each individual label is well separated. At later epochs repeat the proximity check and measure contamination in the actual halo and rotation-curve apertures. The traced count alone cannot establish a million high-resolution particles in the final galaxy.

Verify the retained small files with `sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256`. The original log, executable, target list and shards remain under /gpfs/kjhan/RAR_QUMOND/runs/g480_reach_1761839.
