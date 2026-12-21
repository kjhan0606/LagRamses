# Native inputs for the wide region

Use only a verified pair with the same initial noise and enough
space around all 7,153 tagged voxels for the CDM interpolation
stencil. Follow the two layouts of 1790387. For both readers set
the metal mass fraction to zero and the initial hydrogen and helium
mass fractions to 0.76 and 0.24. Keep the L11 refinement mask in
passive slot 13 of the ΛCDM input and in slot 14 of the QUMOND
input. QUMOND uses slot 13 for the initial level divided by 128.
The gas origin mask is smaller. Write that selection separately
from the reader fields to avoid changing refinement or formation
criteria. It is an initial selection only. No reader will advect
this auxiliary array until a dedicated scalar is configured.
