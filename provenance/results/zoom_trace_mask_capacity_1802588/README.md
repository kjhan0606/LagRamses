# Initial RAMSES capacity for the elongated zoom regions

We counted level-8 through level-12 grids and ΛCDM particles for the three box regions in the [same 25 comoving Mpc/h parent](../zoom_target_grids_1802267/). The calculation applies the grafic2 box selection to the recorded finest Poisson mesh, restricts the mask to the coarser meshes, and applies the reader's smoothing rule. Each active oct contains eight children. The G451 control starts from its actual GRAFIC mask. The census reproduces every per-level count, all 7,291,863 octs, and the 51,043,042 CDM particles counted by the [G451 reader](../zoom_first_mass_1801836/).

| Region and choice | Initial octs | Initial CDM particles | Finest cells selected |
| --- | ---: | ---: | ---: |
| G1059, box | 13,679,032 | 95,753,225 | 74,259,240 |
| G487, box | 79,162,892 | 554,140,245 | 521,327,016 |
| G487, traced cells plus four fine cells | 5,776,407 | 40,434,850 | 16,454,656 |
| G503, box | 190,157,688 | 1,331,103,817 | 1,288,454,952 |
| G503, traced cells plus four fine cells | 10,756,901 | 75,298,308 | 36,639,232 |

The current ΛCDM reader allocates 40 million octs and 256 million particle slots. Both full boxes exceed both limits. The four-cell buffer spans 24.4 comoving kpc/h on each face of each traced parent cell. The union includes all 4,096 fine children of every traced parent. For both G487 and G503 the full union lies inside the native finest mask. An eight-cell buffer would extend outside the native finest mask by 88,960 and 31,232 fine cells, respectively. The field-generation grids and random seeds are identical in these comparisons. A compact mask would change the region under high-resolution evolution in both gravity models.

These counts apply to the initial domain. They do not measure the final number of particles in a halo, low-resolution contamination, peak process memory, or convergence of circular speeds. The rectangular GRAFIC files still set the input composition storage requirement, about 17.7 GiB for G487 and 41.6 GiB for G503 before changing the staging method. No simulation or initial fields were modified. The four-cell compact mask is a candidate for a matched reader test. G1059 can keep its original box under the current numerical capacities.
