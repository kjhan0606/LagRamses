# Initial conditions for the second paired zoom

Grammar 1790373 used b5b6c611 at z = 99. The two lagMUSIC runs used
identical noise arrays over L8–L14. The translation (−116, −40, +46)
places the original cell (244, 168, 81) at fractional box coordinates
(0.501953125, 0.501953125, 0.498046875). The masks agree at every level.
The two models have different transfer functions. The QUMOND calculation
starts from GR transfer functions for baryons without CDM and a Λ background.

The L8 gas density contrast differs from the translated parent by
0.000190% in relative RMS for QUMOND and 0.819% for ΛCDM. The largest
relative RMS among gas velocity components is 0.0588% and 2.362%,
respectively. These are differences between zoom and parent within
each model. The first [ΛCDM zoom](../peak_reference_zoom_1781057/measures.txt)
also reached 2.362%. The local flux test measures how much this
matters in the inner region.

At the initial epoch all 8,650,752 CDM sample centres in the 33 parent
cells and their cloud-in-cell stencils lie inside the fine mask after
displacement. The minimum margin is five cells. The largest displacement
along one axis is 18.56 L14 cells. No coarser candidate can enter the
aperture under the tested initial displacements. These checks place no
lower bound on the particle count of a future galaxy.

The run used 18,540,347,577 bytes before the final manifests. The GRAFIC
files remain on Grammar. The small files here include their checksums.
Run `sha256sum -c artifacts.sha256` in this directory to check the summary
and manifests. The input and product checks require the run directory.
