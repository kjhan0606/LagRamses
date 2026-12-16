# First matched-epoch FDM interface comparison

Grammar 1765791 used the [synchronous clock-verified CPU solver](../fdm_amr_sync_1765787/).
Each of the all-wave AMR, HJM-parent/CN-wave AMR, and uniform
128³ cases completed four gas and FDM intervals. Each wrote a
checkpoint at initialization and at scale factor 0.0101.
Both AMR cases contained the same fixed patch. The recorded total
gas mass had no measurable drift at stored precision, and the
fractional FDM mass change was below 7.8e-13 in each case.

The analysis reconstructs the periodic Poisson force from gas and
FDM densities on a common 128³ mesh and subtracts the corresponding
initial field in each case. The table gives the RMS difference
between the resulting changes, relative to the RMS change of the
second case in the same region.

| Region | HJM–wave vs all-wave AMR | All-wave AMR vs uniform | HJM–wave AMR vs uniform |
| --- | ---: | ---: | ---: |
| Fine interior | 0.3467 | 3.3727 | 2.2854 |
| Fine interface | 0.3004 | 3.5025 | 2.5481 |
| Coarse interface | 0.1310 | 0.3075 | 0.3312 |
| Coarse exterior | 0.0076 | 0.0188 | 0.0170 |

The FDM mass inside the fixed refined region increases by
1.95e-7 or 2.05e-7 code units in the two AMR runs. The same spatial
region in the uniform run loses 4.96e-8. This quantity is an
integrated mass change rather than an independently measured pair of
face fluxes. The AMR and uniform runs share the physical input modes,
while the AMR wave initialization samples the base GRAFIC field at
all levels and the uniform run initializes from the fine grid.
Subtracting the initial force does not equate the initial phase and
density fields before they evolve. The all-wave AMR and HJM–wave
AMR comparison also shares the initial patch and gas input.

These four steps establish a measurable interface-sensitive difference
despite the conserved global inventory and matched clock. They do not
establish transport convergence or isolate flux error from the differing
initial field representations and numerical evolution. Analysis
1765809 measures the initial force mismatch and the evolving mismatch
after restricting to common long-wavelength modes. Grammar 1765803
independently tests a stricter child interval on the synchronous path.
[Verified results](interface.json).
