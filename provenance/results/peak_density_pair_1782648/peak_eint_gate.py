"""Reject recorded negative internal energy before a cooling update."""


def reject_negative_internal_energy(logs):
    """Inspect every supplied MPI rank's Godunov/synchronization alerts.

    The per-level diagnostic emits this label only for negative states.
    Absence of an alert cannot establish positivity at uninstrumented stages.
    """
    for rank, text in enumerate(logs):
        if "godunov+sync lev=" in text:
            raise ValueError(f"Negative pre-cooling internal energy on rank {rank}")
