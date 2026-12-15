# Scale dependence of the Group 480 refinement test

Grammar 1760331 at 7144dd91 reads the two [L11 histories](../g480_threshold_1759618/README.md) on identical clocks. The initial fields agree. The [table](history.csv) contains the twelve subsequent samples. The virial region uses 1,170 parent elements common to five virial selections. The inner region uses the union of 48 parent elements associated with the central apertures in the low-resolution parent. These overlapping selections label initial mass elements before collapse.

For each region subtract one mean vector and split the common L10 field into L8 parent averages, L9 averages minus L8 and L10 minus L9. Weight every L10 block equally. The [implementation](../../tools/g480_bands.py) checks the three cross terms and total squared norm. Grammar 1760327 at 3f19d716 recovered a synthetic pattern with one distinct component on each scale plus a constant shift. These scales describe the initial lattice and do not follow instantaneous AMR cell sizes.

The [comparison](../../tools/g480_sensitivity.py) reports RMS change divided by the threshold-eight RMS within each band. The power fraction is that band's share of the total squared change. The final total rows reproduce the earlier [direct differences](../g480_threshold_1759618/impact/impact.csv) at a = 0.02704831.

| Selection | Total RMS change | L8 share | L9 minus L8 share | L10 minus L9 share | L10 minus L9 RMS change |
|---|---:|---:|---:|---:|---:|
| Virial intersection | 0.16987% | 10.78% | 26.58% | 62.64% | 2.4844% |
| Inner union | 0.03235% | 93.58% | 4.74% | 1.69% | 0.0415% |

Across the twelve samples the finest retained band contributes 53.33 to 63.93 per cent of the squared change in the virial intersection. The L8 average contributes 81.07 to 96.12 per cent in the inner union. A small overall difference can conceal appreciable changes in the finest band. This comparison measures sensitivity to refinement at one particle mass. It cannot establish late halo force convergence or constrain an observed rotation curve.

Grammar 1760328 compares the initial L11 and L12 accelerations after 1759091. Grammar 1760332 uses the same decomposition after the L12 history 1759575. At each overlapping L11 clock the paired analysis retains the L12 bracket and weight. A control_to_fine_ratio below one means the threshold-four L11 field lies closer to L12 than the threshold-eight field does. Neither control is an exact solution. Verify the local files with sha256sum -c artifacts.sha256.
