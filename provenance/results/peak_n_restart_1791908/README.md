# Newtonian baryons at l_PP after restarting from step 8

Grammar 1791908 reused the checkpoint and executable from 1782256.
The calculation restored the Hilbert decomposition with 16 MPI ranks
and advanced one interval of 0.0425 in supercomoving time. The header
recorded Newtonian gravity. Both logs report zero iterations for the
phantom-density solve. The mesh contained 47,607,589 leaves.

The volume RMS acceleration differed from the uninterrupted run by
−5.73 × 10⁻¹⁴ on loading and +2.11 × 10⁻¹⁴ after one interval, in
relative terms. The maximum normalized inventory difference was
3.17 × 10⁻¹¹ or less. The largest recorded solver residual was below
9.73 × 10⁻¹⁰. The [other site](../peak_n_restart_1791909/) used a
different executable. Neither comparison bounds local errors or
the accumulated effect of restarting over a longer integration.

The original directory is `/gpfs/kjhan/RAR_QUMOND/runs/peak_n_restart_HoZPNxBn`.
Verify the compact files with `sha256sum --strict -c artifacts.sha256`.
The input and log manifests refer to files on Grammar. No new dump
or backup was written.
