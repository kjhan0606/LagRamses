# QUMOND force accuracy by leaf width and distance to a refinement interface

Grammar job 1775242 completed in 24 seconds at revision 310cc858 using
the wide solver objects from 1775113. The three base resolutions have
8, 16 and 32 cells per dimension and two additional levels. The finest
spacing is 1/128 of the box in the largest test. The uniform 128³
control agrees with the face-average prediction within 9e-16 relative
RMS at both epochs. The old two-resolution summaries match byte for
byte. The test evolves no gas and writes no snapshots.

At a = 0.02 the [error decomposition](../qumond_force_split_1775221)
gives the following volume-weighted vector RMS ratios for the 32³ base.
The first five rows include cells of different sizes. The last three
partition the cells at least three face crossings from an interface.
The signed cross term in measures.txt matters when comparing the norms.

| Region | Leaves | Total | Uniform | Adaptive minus uniform |
|---|---:|---:|---:|---:|
| Base to intermediate interface | 9,984 | 3.789% | 2.463% | 2.366% |
| Intermediate to finest interface | 19,968 | 2.699% | 0.808% | 2.735% |
| Either interface | 29,952 | 3.655% | 2.302% | 2.421% |
| One crossing away | 28,800 | 2.804% | 2.628% | 0.503% |
| Two crossings away | 27,648 | 2.901% | 2.824% | 0.322% |
| Interior, width 1/32 | 18,048 | 3.919% | 3.867% | 0.139% |
| Interior, width 1/64 | 13,824 | 1.009% | 1.041% | 0.264% |
| Interior, width 1/128 | 86,528 | 0.202% | 0.237% | 0.174% |

On the finest interior cells the total changes from 0.735% to 0.202%
as the base resolution doubles from 16³ to 32³. The populations change
because the buffer is measured in face crossings. The comparison is
not a fixed-volume convergence order. At a = 0.05 the finest interior
error is 0.192%. At the intermediate to finest interface the adaptive
difference exceeds the uniform error at both epochs.

Columns follow the earlier archive. Region 6 pools all interior levels.
Regions 7, 8 and 9 separate the base, intermediate and finest interiors.
Empty regions have no row. Job 1775234 found a zero reference norm
in the 32 base-level interior leaves of the 8³ test. ZERO_REGION rows
give the residual field RMS divided by the full box reference RMS for
those cells. The values are 0.906% and 0.889% at the two epochs.

For galaxy work measure both local resolution and face distance at
each sampled radius and compare matched physical apertures as the
mesh changes. The planar test cannot set a universal buffer width,
give disc force errors or certify cosmological accuracy.
