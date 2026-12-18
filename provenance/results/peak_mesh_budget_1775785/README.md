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

The staged decks under /gpfs/kjhan/RAR_QUMOND/runs use revision 74b9c3da.
Job 1775793 (peak_pilot_l14_1775743_l) tests initial CDM, gas and L15
AMR eligibility. Jobs 1775794 and 1775795 (suffixes q and n) use the
same gas, L14 ceiling and timestep cap, changing only use_mond. They also
require the matched L13 comparison 1775653. All three require 1775757,
1775762 and 1775787. They request one step with no dumps or backups.
For the CDM-free runs the L14 input mass unit is eight times smaller.
Increasing each m_refine coefficient by eight preserves the density
criterion on common levels. The cloud width spans two L14 cells.
These are registered tests. The smaller patch and new short waves
preclude interpreting a ratio of whole-box RMS forces across L13 and
L14 as a local force convergence measurement.
