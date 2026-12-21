# Initial mass associated with the same parent cells in two cosmologies

The common identifiers come from the z=0 collisionless parent and its original level-8 positions. Each row in origins.csv.gz identifies one parent particle, its initial cell, the periodically shifted cell used in the zoom, and membership in the smaller r2 selection. It gives the summed initial gas mass of its 4096 level-12 descendants separately for each cosmology, in units of that model's total homogeneous box baryon mass. The identifiers describe initial locations. They are independent of the native star particle counter.

The final column sums the smaller of the two normalized initial gas masses in each fine cell of that parent. Normalize each field separately by the mass inside the exact r3 trace. The sum over the trace is one minus the total variation distance of the normalized distributions. The coarser statistic adds fine masses into their parent first. Grouping can only increase or preserve the overlap. Neither number is a late-time counterpart fraction. Both include the near-homogeneous density at redshift 99. Equal initial positions can have different density perturbations and velocities.

The jobs read the original masks to check complete finest-level coverage. They verify the selected positions, GRAFIC geometry and particle IDs against the parent catalogues. Reading the compressed table back verifies the identities and gas mass columns. There is no extra RAMSES output. In the hydro production configuration the birth mask uses the final scalar and the reader explicitly checks nvar=18 or 19 depending on model (patch/lagRamses/read_hydro_params.f90). Replacing this scalar would change where stars can form. The catalogues supply starting weights for independent transport. Tracking mass exchange and stellar ancestry still requires subsequent transport information.

| Target | Registration job | Initial-condition prerequisite |
| --- | ---: | ---: |
| G434 | 1803870 | 1802010 |
| G451 | 1803876 | 1801685 |
| G470 | 1803877 | 1801818 |
| G1059 | 1803878 | 1802278 |
| G487 | 1803879 | 1802632 |
| G503 | 1803880 | 1802633 |
