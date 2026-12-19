# Calibrated QUMOND checkpoint at q_PP

Grammar 1790529 (5a141a31) finished in 55 min 4 s on 16 MPI ranks.
The code advanced nine intervals. It saved step 8 at expansion factor
0.01007596192292711 (z = 98.25) to compare with the
[first site](../peak_dual_series_1782177/). The ninth interval
provides the uninterrupted reference for job 1790621. The median
duration of intervals 1 to 7 in the zero-based log was 254.26 seconds.

The HDF5 file contains 47,607,589 leaf cells and occupies
10,653,559,552 bytes. The smallest gas density and specific thermal
energy were 0.997393 and 1.6660e−12 in code units. The total gas mass
changed by 1.83e−12 in code units between the first and ninth endpoints.
The largest reported gravity residual was 9.96324e−10. This residual
does not bound the local force error at refinement boundaries.
The checks found no stellar or black hole births.

The writer used mode 127. Job 1790621 must independently verify the
native widths and the restored step. The snapshot and rank logs remain
under `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_early_q_1790529`. The
job checked the inputs. The dependent runs recheck the raw snapshot
and log digests. Run `sha256sum -c artifacts.sha256` here to verify
the compact copy. No matched ΛCDM or Newtonian field enters this result.
