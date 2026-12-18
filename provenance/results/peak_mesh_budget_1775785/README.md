# Compact pilot preparation and regression

Grammar 1775785 at 61a9def2 reproduced the archived LCDM 1775559 mesh
and post-merge inventories and QUMOND 1772596 summary byte for byte.
The earlier replay 1775780 reported identical counts in a different
JSON key order. This version writes increasing refinement levels.

The 100 Mpc/h LCDM mask and the native smoothing rules predict
7,136,160 physical octs and 49,953,121 CDM particles. Every mass class
matches the L13 run. The unbuffered estimate of 6,715,281 octs omits
additional refinement for mesh consistency. Neither count includes
MPI ghost overhead. Slurm reported maximum task RSS of 6,363,236 KiB
at eight ranks in 1775559 and 9,705,612 KiB at sixteen ranks in the
25 Mpc/h QUMOND run 1772596. These measurements guide resource requests
only. They do not establish L14 peak usage.

Grammar 1775787 will apply the projection to the compact L14 mask
after 1775743. It checks the integer particle mass sum, the whole
hierarchy, grid and particle capacities and the size of generated
composition fields. The L14 startup also depends on a separate
displaced-particle check and gas transport measurement.
