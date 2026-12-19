# QUMOND restart at q_PP

Grammar 1790621 finished in 22 min 44 s. It read the mode-127 output
from [1790529](../peak_qpp_early_q_1790529/) at step 8 and advanced
one interval of 0.0425 in supercomoving time. The restarted field
RMS values differ from the uninterrupted reference by at most
3.96 × 10⁻¹⁴ in relative terms. The largest recorded solver residual
was 9.77 × 10⁻¹⁰. The largest relative error in the inventory records
was 2.33 × 10⁻¹⁰. The mesh contained 47,607,589 leaves.

The comparison covers one interval without stars or sinks. RMS agreement
does not bound local force errors. The next job 1790641 depends on this
test and reads the original checkpoint. The test did not write a snapshot
or backup. The compact archive passes `sha256sum --strict -c artifacts.sha256`.
Raw rank logs remain in /gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_resume_1790621.
